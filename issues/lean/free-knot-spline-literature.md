# Free-knot spline statements: what the literature already holds

Date: 2026-11-24. Status: a review at the user's request ("we need to review literature to ground these things and not re-invent established results"). Read by the main session with mdnav. Companion to the [statements brief](free-knot-spline-statements-brief.md); IDs are that brief's and the [BARS theory brief's](../../lean/Protolemmata/BARS/bars-theory-brief.md).

## Source

Schumaker, *Spline Functions: Basic Theory*, third edition. Markdown at `D:\aghado01\bibliotecha\codices\Schumaker2007`, one file per chapter, each theorem a third-level heading. The reading journal with byte anchors is under that folder's `.doc-dive\`.

- **Read,** statements and proofs: Chapter 4, §§ 4.1 to 4.3, 4.6, 4.7 and 4.9, by theorem; Chapter 5, §§ 5.2 to 5.4; Chapter 12, §§ 12.1 and 12.2; the Supplement's notes on Chapter 4.
- **Not read:** Chapters 2 and 3, which the results below cite by number; §§ 4.4, 4.5 and 4.8 (Theorem 4.61 was read for S7); Chapters 6 to 11 and 13.
- **Its notation:** order m is degree + 1. K is the sum of the knots' multiplicities. Nᵢᵐ is the normalized B-spline, D₊ the right derivative, S⁻ the count of strict sign changes, Z a count of zeros with multiplicity.

## What is established, by statement

| Here | Schumaker | What it says | Effect |
|---|---|---|---|
| Layer 0; S52a | Def 4.1; Thm 4.4, 4.5 | The spline space is the piecewise polynomials of order m, one piece on each [xᵢ, xᵢ₊₁), whose derivatives up to m − 1 − mᵢ agree at knot xᵢ of multiplicity mᵢ. Its dimension is m + K | The carrier is this space. Take its parametrization: an order, and a multiplicity for each break. The half-open pieces and the right derivative settle which piece owns a break |
| `SplineExtrema`'s polynomial on each span | Thm 4.9, 4.14, 4.18 | The B-splines are a basis of that space. Each is a spline on its own knots, and on a knot interval the m active ones span the polynomials of order m | It is the definition of the space the basis spans. It belongs to the polynomial basis (`SplineBasis`) and not to the sampler: a basis whose pieces are not polynomials (Chapters 9 and 10) does not have it |
| A2; B1.7; S52b | Thm 4.49 | D₊s is a right-continuous spline of order m − 1 on the same knots, with multiplicities min(m − 1, mᵢ) | A2 with its multiplicities, and the carrier step of the derivative ladder |
| A3 | Thm 5.16, 5.17 | The antiderivative is a spline of order m + 1, with its coefficients | A3 |
| A4 | Thm 4.16, 5.9 | The B-coefficients of a derivative are scaled differences (5.15) | A4 is held. The theory brief cites de Boor, which is not on the shelf |
| A6; S50a for B-splines | Thm 4.17, 4.20, 4.38 | Positivity, support, partition of unity, and ‖s‖∞ ≤ ‖c‖∞ | The bridge's facts. Positivity and the partition of unity are short inductions on the recursion (4.22), and the norm bound follows from them |
| New: A6's converse | Thm 4.38, 4.41, 4.42; Supplement | ‖c‖∞ ≤ D(m)·‖s‖∞ with D(m) independent of the knots; d_m ≤ D(m) ≤ (2m − 1)·9^(m−1) and d₄ = 5. The Supplement reports a later bound below m·2ᵐ | A band on the curve and a band on its coefficients are equivalent, up to a constant that does not depend on where the knots are. For cubics it lies between 5 and 64 |
| S65 | Thm 4.13 (4.19); Thm 4.23 (4.40) | A B-spline at an m-fold end knot is ((y_{i+m} − x)/(y_{i+m} − yᵢ))^(m−1). The integral of Nᵢᵐ is (y_{i+m} − yᵢ)/m | S65's premise and its integral. The mass formula holds for every column, not only the corner |
| O2's flat span | § 4.7's opening; Def 4.45 to 4.47 | Zeros are counted with multiplicity, isolated or on an interval. "As soon as we take their derivative, zero intervals may appear" | The flat span has an established count. O2.1 takes it in place of a new convention |
| B1.6 | Thm 4.53, 4.54 | Z(s) ≤ m + K − 1 for s ≠ 0, and the bound is attained | Applied to D₊f: a cubic with k simple knots has at most k + 2 critical points with multiplicity, so at most ⌈(k + 2)/2⌉ peaks. Summing B1.6 over spans gives 2k + 2 |
| B4.3 | Thm 4.50 | Rolle for continuous splines: Z(D₊s) ≥ Z(s) − 1 | B4.3's tool, with multiplicities |
| A refinement | Thm 4.58 | Budan–Fourier for splines on (a, b) | A tighter count on a window, from the signs of the derivatives at its ends |
| Variation diminishing | Thm 4.9 (4.13), 4.76, 4.77 | S⁻(Σ cᵢNᵢᵐ) ≤ S⁻(c) | Held; the theory brief has it as cited and not on the shelf. With A4, the sign changes of f′ are at most those of the differenced coefficients: a bound on a draw's raw peak count from its coefficients alone |
| S49 | Ex 4.74, 4.75 | Nonnegative coefficients give a nonnegative spline; increasing coefficients give an increasing spline | A sufficient test from the coefficients. S49's sign test stays the exact one |
| D4 | Thm 4.22 | A bound on the derivatives of Nᵢᵐ through the smallest local knot gaps | The Markov-type bound the theory brief cites. A band on f bounds f′ only through those gaps |
| S55a, S55b | Def 12.1; Thm 12.2 | A tensor-product spline restricted to an axis line is in that axis's spline space (12.7). On each cell it is a tensor-product polynomial (12.8) | S55a and S55b are Theorem 12.2 |
| S50b for tensor B-splines; S66 | Thm 12.4, 12.5 | Positivity, support and partition of unity (12.18); derivatives one variable at a time (12.21); the Taylor form on a cell (12.23); a dual basis that factorizes | The equivalence of coefficients and sup-norm extends, with the product of the axes' constants |
| S50c, S58c | Supplement: Thm S.1, S.2 | The spline lies in the convex hull of its control polygon L, with \|s − Ls\| ≤ (y_{k+m} − y_k)²·‖Δ²c‖/(8(m − 1)). Tighter two-sided linear enclosures exist. Under knot insertion the control polygons converge at the rate of the squared mesh | Tier 3's enclosure has an established error bound, so its tolerance can be derived and not chosen. Knot insertion to full multiplicity gives the Bernstein form of each piece; that is a standard fact and not from the text read |
| The span polynomial, in code | Def 5.14; Alg 5.15 | The piecewise polynomial representation, with coefficients D₊^(j−1)s(xᵢ)/(j − 1)! from the derivative recursion | See "For the code" |

## Not in Schumaker

- **Zeros, critical points and extrema of tensor-product splines.** § 4.7 is a one-variable theory. S56, S57, S58a and S58b have no counterpart there.
- **Prominence, persistence, merge trees, and any convention for a maximum at the end of a window.** Decisions 1, 2 and 5 of the brief are not informed by it.
- **Pooling over draws and the sampler** (Layers C and E).

## Where to look next

### Held

Found on 2026-11-24 by a scan of the inventories under `D:\aghado01\codex-scientiae\supellex-private\PDFs` and `...\gauntlet` (588 records, titles and abstracts). Each was identified by its title; the three marked † also by their first page. None has been read for this work yet.

| For | Source | Where | Why it is a lead |
|---|---|---|---|
| Prominence, the window's ends, the foundation (decisions 1, 2, 5; O3, B3, MP-3) | Edelsbrunner and Harer, *Computational Topology: An Introduction* † | `PDFs/textbooks/Edelsbrunner2008.pdf` | By section, with the page of the PDF file: piecewise linear functions (VI.3, 174), Reeb graphs (VI.4, 180), persistent homology (VII.1, 190), extended persistence (VII.3, 204), how a diagram changes along a path of functions (VIII.1, 222), the stability theorems (VIII.2, 228). The theory brief lists it as not on the shelf |
| The same | Dey and Wang, *Computational Topology for Data Analysis* | `PDFs/textbooks/DeyWang2021.pdf` | By its contents: levelset zigzag persistence and its correspondence to sublevel and to extended persistence (§ 4.5, page 129 of the PDF file), Reeb graphs and their distances (Chapter 7, from page 185) |
| The closed end, with its algebra, in TeX | *One Diamond to Rule Them All: Old and new topics about zigzag, levelsets and extended persistence*, arXiv 2210.00916 | `gauntlet/ph-zigzag/2210.00916v2` | Its abstract calls it a self-contained introduction to the foundations of extended and zigzag persistence. It has TeX, so it can be read now, ahead of the conversions |
| The barcode of a path complex, and its updates (MP-3) | *Revisiting Graph Persistence for Updates and Efficiency*, arXiv 2302.12796; also 2112.02352 and 2307.07462 on updating zigzag barcodes and vineyards | `gauntlet/ph-zigzag` | Persistence on graphs, which a curve's candidate list is, and how a barcode changes when the function does |
| The bridge's premise, as statisticians state it | Ghosal and van der Vaart, *Fundamentals of Nonparametric Bayesian Inference*, Appendix E, "Polynomials, Splines and Wavelets" | `PDFs/textbooks/Ghosal2017/9781139029834.020.pdf` | The B-spline facts the Bayesian theory uses. All appendices A to L are present |
| D1's hypotheses (S66) | Cohen-Steiner, Edelsbrunner and Harer, *Stability of Persistence Diagrams* | `PDFs/other/s00454-006-1276-5.pdf`; an earlier version at `PDFs/textbooks/Cohen-Steiner2005.pdf` | The cited theorem behind the `diagram_stability` axiom. The theory brief has it as not checked |
| Bands on a surface and on its derivatives (S66, D4, C6) | Yoo and Ghosal, *Supremum Norm Posterior Contraction and Credible Sets for Nonparametric Multivariate Regression*, arXiv 1411.6716 † | `PDFs/Bayesian/Ghosal2015-1411.6716v3.pdf` | Tensor-product B-splines; sup-norm contraction and credible sets for f and its mixed partial derivatives. The inventory lists the wrong authors |
| The gate as a statistical threshold (D3) | AuToMATo, arXiv 2408.06958 | `gauntlet/mapper/2408.06958v3` | Persistence-based mode selection with a bootstrap that separates significant peaks of an estimated density from the rest |
| The same, and modes across scales | Chazal and Michel (2021); Wasserman (2016); *Density Evolution*, arXiv 2606.00233 | `PDFs/textbooks/ChazalMichel2021.pdf`, `Wasserman2016.pdf`; `gauntlet/kisungyou/2606.00233v1` | Reviews: confidence sets for diagrams, modes, and a density followed across smoothing scales |
| Peak sets as point processes (MP-4, C4) | Daley and Vere-Jones, *An Introduction to the Theory of Point Processes*, volume I | `PDFs/textbooks/Daley2003.pdf` | The intensity measure, of which λ's additivity is the definition |
| Move mixtures and reversibility (S62, S64) | Tierney, *A Note on Metropolis–Hastings Kernels for General State Spaces* † | `PDFs/other/Tierney1998.pdf` | The measure-theoretic form. The theory brief has it as not checked |
| The uniform birth (E3) | Denison, Mallick and Smith, *Automatic Bayesian Curve Fitting* | `PDFs/Bayesian/Denison_1998_ABCF.pdf` | The theory brief has it as not checked |
| The count law's condition | Chen and Chen (2008), extended BIC † | `PDFs/Bayesian/ChenChen2008.pdf` | Held since 2026-11-21: all 13 pages of *Biometrika* 95(3), 759–771. The BAMRS brief says it is not held and quotes its condition from memory. The text layer drops the Greek letters. With κ and γ restored, Theorem 1 assumes pₙ = O(n^κ) and concludes consistency if γ > 1 − 1/(2κ), "under the asymptotic identifiability condition". That is the brief's form, with one hypothesis the brief does not name |
| A knot that costs a slice; the multiresolution candidate | Multivariate Lévy adaptive B-spline regression, arXiv 2108.11863 | `gauntlet/bayesian/2108.11863v4` | A random sum of low-order tensor-product B-splines, each with its own knots, under reversible jump: no full tensor grid |
| The same | Li and Villani, *Efficient Bayesian Multivariate Surface Regression* | `PDFs/Bayesian/sjos.12022.pdf` | Free knot locations for surfaces, additive and interactive |
| The same | Yuan, Chen and Zhou, knot selection from a multi-resolution basis; Bittner and Brachtendorf, free-knot approximation by nonuniform spline wavelets; Lyche and Schumaker, a multiresolution tensor spline method | `PDFs/Bayesian/0740817X.2012.726758.pdf`; `PDFs/SplineWavelets/14095354X.pdf`, `s1064827598344388.pdf` | Refinement and coarsening as operations on B-spline expansions |
| Multivariate spline theory | *Multivariate Splines and Their Applications*, arXiv 2401.08423 | `gauntlet/bayesian/2401.08423v1` | A survey built on Schumaker's results |

Also held and nearer the engines than the readout: the tensor-product and adaptive P-spline papers (arXiv 2211.16218, 2010.03828, 2109.04288), A-splines (1808.01770), Bigelow and Dunson (2007), Krivobokova (2008), MARS via LASSO (2111.11694), and the finite-rate-of-innovation papers under `PDFs/SplineWavelets`.

### What a first look gave

From the PDFs' text layers on 2026-11-24, which drop the mathematical symbols, so no statement is taken from them; and, for extended persistence, from the TeX of arXiv 2210.00916, whose definitions were read with their mathematics. The prominence statements that follow from this are posed as S67 to S74 in the [peak prominence statements brief](peak-prominence-statements-brief.md).

- **Extended persistence is the "closed end".** Edelsbrunner and Harer (VII.3) run the sublevel sets up and the relative homology of the superlevel sets back down, so that every class that is born also dies. Berkouk and Nyckees give the same module for any complex with an injective function, H_p(K₀) → … → H_p(K_n) → H_p(K, L₀) → … → H_p(K, L_n), and four interval types: within the first half, within the second, and two that cross. In the textbook's example the dimension-0 class born at the lowest critical value is paired with the highest. For peaks, read on −f, that pairs the global maximum with the global minimum: the range, which is the value the code gives an end maximum with no higher ground.
- **The "cut end" is persistence relative to a subcomplex that comes first.** That is what `Lemmas/RelativeHomology.lean` and `RelativePersistence.lean` already verify (`IsInitial`, `RelHomology`, `relative_barcode`), with `exists_intervalDecomposition` and `barcode_unique` behind them and `SimplicialFiltration.toComplex` to build one. By their signatures, a path complex on the candidate list with the cut ends ordered first is an instance. Decision 5's default stands: no merge tree is needed for the barcode.
- **VIII.1 is about a path of functions,** not about one-variable signals: the diagram changes only where two cells exchange order. That is the established form of MP-3's regular set (no tie between candidate values).
- **The stability theorem's hypotheses, read from the held paper on 2026-11-24** (Cohen-Steiner, Edelsbrunner and Harer, § 2 and the Main Theorem of § 3; the text layer drops the inequality sign and the norm bars, and the introduction states the bound in words).
  - *The statement.* The space is triangulable, and both functions are continuous and tame. A function is tame when it has finitely many homological critical values and its sublevel sets have finite-dimensional homology in every degree. Homology is over ℤ/2, the diagram is read from sublevel sets, and it lies in the extended plane, so a class that never dies is a point of it.
  - *For S66's axiom.* `diagram_stability_on` names tameness alone and takes any topological space. It restates the cited theorem only if its opaque `Tame` stands for triangulability and continuity as well as the two finiteness conditions.
  - *Which barcode.* On a window the diagram of −f is the barcode with both ends closed, the global maximum's class never dying (S68b, S69). The theorem as cited therefore says nothing about a cut end, the decided default, or about the code's value at an end maximum. Stability for a cut set is a different statement, about the pair of the superlevel set and the cut ends, and needs its own source or a proof on lists.
  - *Curves meet it.* A continuous piecewise polynomial on a window has finitely many critical values, flat pieces included, and its sublevel sets are finite unions of intervals. This is a reading of the definition, not a statement of the paper.

### The BARS compendium

Pointed out by the user on 2026-11-25. `D:\aghado01\graveyard\bibliotecha\bibliotecha\compendia\bars` holds ten papers as markdown, with `_CONTENTS.md` as the index and each paper's reference list under `references/`. They are the sources the BARS engine was written from. Their PDFs are not located.

| File | Paper | Bears on |
|---|---|---|
| `GRE1995.md` | Green, *Reversible Jump Markov Chain Monte Carlo Computation and Bayesian Model Determination* | E3 to E5, S63; the knot prior |
| `DMGK2001.md` | DiMatteo, Genovese and Kass, *Bayesian Curve-Fitting with Free-Knot Splines* | E1 to E5; the readout |
| `WLK2008.md` | Wallstrom, Liebner and Kass, *An Implementation of Bayesian Adaptive Regression Splines (BARS) in C with S and R Wrappers* | The readout as shipped |
| `HYK2024.md` | He, Yang and Kang, the arXiv preprint (v1), with the proofs of its Lemmas 1 and 3 | S60, S61, S63, S64. Only its move schedule was looked at here. The later version did not reach arXiv, is behind a paywall and is not held. Its apparent differences in method are reconciled, from the supplement and the authors' code, in the user's BAMRS planning under `issues/regression/abmrs-bamrs` |
| `BD2005.md`, `HTR2005.md`, `MRA2015.md`, `BM2021.md`, `TN2020.md`, `10.1093.jrsssb-qkaf057.md` | BARS for hierarchical data; Bayesian regression of piecewise constants; adaptive Bayesian penalized splines; a robust spline estimator; reversible jump for flux models; heat-kernel Gaussian processes on manifolds | Not read here |

Read on 2026-11-25: Green § 4.2 and § 4.3; DiMatteo, Genovese and Kass § 2, § 3.1 and Appendix 1, with the feature passages of § 6; Wallstrom, Liebner and Kass § 2.1 and § 3.5 to § 3.7. These conversions keep the mathematics.

**The readout.**

- *It is a push-forward, draw by draw.* Wallstrom, Liebner and Kass § 2.1: each knot draw gets a coefficient draw from its conditional posterior, the curve is evaluated on a grid, and any characteristic φ(f) is sampled by evaluating φ on each draw's grid vector. DiMatteo, Genovese and Kass § 2 give the reason: for functionals of f the uncertainty in β cannot be ignored, so a coefficient vector is drawn for every knot sample. This is S59's rule and the form S80 takes.
- *What ships is one peak, read off a grid.* § 3.5 to § 3.7: the function's maximum and its location, each with a posterior mean, a posterior mode and a quantile interval (0.025 and 0.975 by default). The location is the argmax of the grid vector. No other feature is built in.
- *The nearest thing to prominence* is in DiMatteo, Genovese and Kass § 6: the drop from the first, highest peak to the following trough, reported for each condition as a posterior mean and deviation. It is a one-sided depth, the peak's value less its floor on one side (`floorR`), for one named peak.
- *So the rest is this repository's.* Exact candidates on each span, several peaks, a gate on prominence, the choice at the window's ends, and pooled fields have no statement in these papers. Their grounding is Schumaker and the persistence sources, as the briefs have it. The grid readout is the established baseline that the waiting item on first-pass grid density compares against.

**The sampler.**

- *E1* is DiMatteo, Genovese and Kass § 2: ξ given k is induced by Dir(1, …, 1) on the simplex. Their count prior is Poisson, or uniform on {1, …, K₀}.
- *E3 to E5* are § 3.1 and Appendix 1, as the theory brief states them. The birth density is the mixture (1/k)·Σᵢ h_B(ξ* ∣ ξᵢ) over the knot that is perturbed, the death picks one of k knots, and (A1) is the pairwise balance of S62a, stated for k ≥ 1. The schedule and b_k·p(k) = d_(k+1)·p(k + 1) are Green's (§ 4.3), who takes c as large as b_k + d_k ≤ 0.9 allows. DiMatteo, Genovese and Kass take c = 0.4 from Denison, Mallick and Smith.
- *S63's corrected form is in Green.* Green's proposal ratio d_(k+1)·L / (b_k·(k + 1)) holds at every k, with d₀ = 0 and k = 0 included, so the birth from k = 0 and the death back are a ratio pair. The source's pair multiplies to b₀. A knot-centred birth has no knot to centre on at k = 0, and Appendix 1 does not treat it. The engine draws from its base there (`KnotBirthDensity`), as Green's uniform birth does.
- *Green's knot prior is a different E1.* § 4.2: given k, the positions are the even-numbered order statistics of 2k + 1 uniforms, chosen because a short interval that holds no data is barely penalised by the likelihood. The density is (2k + 1)!/L^(2k+1) times the product of the k + 1 spacings, which gives the birth's prior ratio as Green prints it: 2(k + 1)(2k + 3)/L² · (s* − s_j)(s_(j+1) − s*)/(s_(j+1) − s_j). It is the soft form of what the support gate (E7) does by admission. Not posed as a statement.
- *A citation to correct in the engine.* `DmgkSchedule.cs` cites Green § 4.1 for the schedule and for the constant. In the held copy § 4.1 is the coal-mining data and both are in § 4.3.

### The bibliotecha compendia

Pointed out by the user on 2026-11-25. `D:\aghado01\bibliotecha` now carries inventories: `inventory.jsonl` at the root lists every codex, compendium paper and corpus item with its kind, and each compendium folder has its own. Two compendia bear on this work.

| Folder | Paper | Bears on |
|---|---|---|
| `compendia/persistence/cohen_steiner_2005` | Cohen-Steiner, Edelsbrunner and Harer, *Stability of Persistence Diagrams*, the 2005 proceedings version | D1, S77, S78 |
| `compendia/persistence/chazal_michel_2021`, `wasserman_2016` | The two reviews | D2, D3, S79, S80 |
| `compendia/mh-mc-mcmc/Tierney_1998_metropolis_hastings` | Tierney, *A Note on Metropolis–Hastings Kernels for General State Spaces* | E4, E6, E8, S62, S64 |
| `compendia/mh-mc-mcmc/Roberts2004` | Roberts and Rosenthal, *General state space Markov chains and MCMC algorithms* | Convergence, cited with no Lean target |

`compendia/persistence/errata.md` and `Roberts2004/errata.md` list source errata, also marked inline. Read on 2026-11-25, with the mathematics: Cohen-Steiner, Edelsbrunner and Harer § 2 and § 3.1; Tierney in full; Wasserman § 4.2 and § 4.4; Chazal and Michel § 5.7 and § 6.2; Roberts and Rosenthal § 2 to § 2.2 and Theorem 4 with its discussion.

**Stability.**

- *The Main Theorem, as printed.* For a triangulable space X and continuous tame f, g : X → ℝ, d_B(D(f), D(g)) ≤ ‖f − g‖∞. This confirms the reading of 2026-11-24, which was made from a text layer without the inequality sign. Tame is finitely many homological critical values and finite-dimensional homology of every sublevel set. The diagram lies in the extended plane, holds the diagonal with infinite multiplicity, and the distance between points is the larger coordinate difference.
- *S77 and S78 are that bound, unfolded.* A bijection of diagrams within ε pairs off-diagonal points whose births and deaths each differ by at most ε, pairs classes that never die with each other, and sends the rest to the diagonal. A point (b, d) is within ε of the diagonal exactly when its length |d − b| is at most 2ε. That is `BarClose ε` on the matched bars and the bound 2ε on the unmatched ones in `peakBarcode_stable`.
- *Lists are covered by the paper, with closed ends.* § 2 names piecewise linear functions on finite simplicial complexes as tame, with critical values among the vertex values, and identifies the diagram of a filtration that adds one simplex at a time with the pairing of the persistence algorithm (the k-Triangle Lemma). A candidate list on a path is such a function, and S75's union-find pairing is that algorithm. The cut end is outside the paper, as found before; S77 proves it on lists for any cut set.
- *The gate at 2ε is the established significance rule.* Wasserman § 4.2 and § 4.4, and Chazal and Michel § 6.2, both report the rule of Fasy et al. (2014): take a level-α bound η on the bottleneck distance, obtained from a sup-norm band on the function through the stability theorem, and call a point significant when it lies farther than η from the diagonal. In lengths that is a prominence above 2η. S79 and S80 are this rule for counts: `peakCount_sandwich` needs the gate above 2ε, and S79d shows the upper bound fails at every gate at or below it. Fasy et al. itself is still not held.
- *Corrected readings.* Chazal and Michel § 6.2 print a band at vertical distance η/2 from the diagonal, a ball "of radius α" and boxes "of side length 2α". By the distance above, the band is at vertical distance 2η, and the radius and half-side are η. This is not in `errata.md`. Wasserman's threshold is a quantile of the distance scaled by √n, so in the diagram's units it is t/√n; `errata.md` item 15 flags it.

**The sampler.**

- *E4 is Tierney's theorem.* With μ(dx, dy) = π(dx)Q(x, dy), R the symmetric set on which μ and its transpose are mutually absolutely continuous, and r their density ratio there: the kernel is reversible for π if and only if α = 0 μ-almost everywhere off R and α(x, y)·r(x, y) = α(y, x) μ-almost everywhere on R. The usual acceptance is min{1, r(y, x)} on R and 0 off it. His third special case is Green's kernel: the same condition for each ordered pair of model indices, with the chance of choosing the move inside Q. BARS has one move for each such pair (birth, death, relocation), so this is S62a's pairwise balance and S62b's rule that the selection weights enter the ratio.
- *E6 is condition (i).* A target set to zero off an admissible set puts every proposal into the forbidden set outside R, where reversibility forces the acceptance to zero. `moveKernel_eq_zero_of_target_zero` is the pointwise form. S62's flow min(x, y), zero when either side is, matches.
- *E8, and what Tierney adds.* § 4 treats constant weights only, in two constructions: the mixture Σ βᵢPᵢ of the kernels, and one kernel on the mixed proposal Σ βᵢQᵢ. Both are reversible. The second dominates the first off the diagonal, so by his extension of Peskun's theorem its asymptotic variance is no larger, by min{Σ βᵢaᵢ, Σ βᵢbᵢ} ≥ Σ βᵢ·min{aᵢ, bᵢ}. The usual acceptance is the largest of all that keep the kernel reversible. Neither the ordering nor the maximality has a Lean statement here.
- *The birth uses the dominant construction.* The knot-centred birth is a mixture over the knot that is perturbed, and the acceptance ratio takes the whole mixture density q(ξ* ∣ ξ) (DiMatteo, Genovese and Kass § 3.1; `KnotBirthDensity`). That is the mixed proposal of § 4, not a mixture of per-knot kernels.
- *S64 is not in Tierney.* His remark that the diagonal part of the kernel does not enter detailed balance is the reason the accept-only chain is reversible for a reweighted target.
- *Convergence.* Roberts and Rosenthal: reversibility gives stationarity (Proposition 1). On a state space with a countably generated σ-algebra, a chain that is φ-irreducible and aperiodic with stationary π converges to π in total variation from π-almost every start, and its averages obey the strong law (Theorem 4, Fact 5); from every start if it is Harris recurrent. This is the cited premise behind "ergodicity and mixing" in the theory brief. That the engine's moves are irreducible on the admissible set has no statement here.
- *One convention differs.* Roberts and Rosenthal set the acceptance to 1 where π(x)q(x, y) = 0, Tierney to 0 off R. They differ only on a μ-null set. S62 follows Tierney's, through Lean's division by zero.
- *Corrected readings, already in the conversions.* Tierney's "rejection probability" for α is the acceptance probability, and the last term of his check of (ii) is α(y, x).

**Schumaker, Lemma 4.51: a corrected reading.** Found on 2026-11-26 while posing S125. The proof's curve s_δ is printed as c₀·(x − ξ + δ)₊^{m−1}/((m − 1)!·δ^{m−1}) plus corrections (cᵢ − δ^{−i}·c₀/(m − i − 1)!). Its constant term to the right of ξ is then c₀/(m − 1)!, not the jump c₀, so (4.123) fails at order 3 and above. The form that satisfies it is c₀·(x − ξ + δ)₊^{m−1}/δ^{m−1} with corrections (cᵢ − δ^{−i}·c₀·(m − 1)!/(m − i − 1)!). Checked by hand at order 3 and by a seeded sweep at orders 2 to 6. Not in `Schumaker2007/errata.md`. The sandwich (4.124) also has an explicit threshold, δ ≤ min(1, |c₀|/Σ_{i≥1} |cᵢ|/i!), which replaces the source's limit.

**Aldous and Fill, for finite chains.** `codices/Aldous2002` holds all fourteen chapters of *Reversible Markov Chains and Random Walks on Graphs*, with `errata.md`. Asked about by the user on 2026-11-25, after S95 to S97 were posed. Read that day: § 2.1 (Theorems 2.1 and 2.2), § 3.1 with Lemma 3.4, § 11.2.1 and § 11.4.1.

- *S62's flow is their (11.5).* For a proposal matrix K the Metropolis–Hastings chain has π_x·p_xy = min(π_x·k_xy, π_y·k_yx) for y ≠ x, which is `moveFlow_eq_min` with the selection weights inside K.
- *S97's criterion is theirs.* § 11.2.1: with π strictly positive, the chain is irreducible when the graph whose edges are the pairs with min(k_xy, k_yx) > 0 is connected. S97a is that edge condition and S97b that connectivity, on the support of a target that is zero elsewhere. What is this repository's own is that the graph is connected for the engine's moves under the support gate (S95, S96).
- *Which theorem needs what.* On a finite irreducible chain the ergodic theorem (Theorem 2.1) gives the long-run share of time in each state from any start, with no aperiodicity. The convergence theorem (Theorem 2.2) gives P(X_t = j) → π_j and needs aperiodicity. The readout averages over draws, so S97b is what it needs; S97c is for the law of a single draw.
- *The usual acceptance is the best one, in finite form.* § 11.4.1, Lemma 11.1 (Peskun's theorem): a reversible chain for π with p_xy ≤ k_xy has p_xy = β_xy·p_xy^Metro with β symmetric and at most 1, and so an asymptotic variance no smaller, by Peskun's lemma (Lemma 3.4, repeated as 11.5). The first half is three lines from reversibility. This is the finite form of what Tierney proves in general; neither half has a Lean statement here.
- *A corrected reading.* After Lemma 11.1 the text speaks of a "max(1, ·)" acceptance probability; the rule above it is min(1, ·). Not in `errata.md`.
- Not read: Chapter 13's section on continuous state spaces.

**Meyn and Tweedie, for the minorization.** `codices/MeynTweedie2005` holds all nineteen chapters and the appendices of *Markov Chains and Stochastic Stability*, with `errata.md`. Asked about by the user on 2026-11-26. Read that day: the statements of Theorems 13.0.1, 16.0.2, 16.2.4, 17.0.1 and 17.1.7.

- *S99a is Theorem 16.2.4 on a finite space, in a narrower form.* The theorem: if Pᵐ(x, ·) ≥ ν_m for every x, for some measure ν_m, then ‖Pⁿ(x, ·) − π‖ ≤ 2ρ^⌊n/m⌋ with ρ = 1 − ν_m(X). S99a has the same bound and asks the minorizing measure to be δ times the stationary vector itself. The theorem lets it be any measure.
- *What that changes for S99c.* Take the measure to be a point mass at the knot-free configuration. The hypothesis is then that every admitted configuration reaches the knot-free one within a common number of steps with probability at least δ, which is the "down" half of S97 with the stay at ∅. Reaching every configuration from ∅ is not needed for convergence. For the scan this removes the step through the reversed scan. Sent to the chip as the route for S99c on 2026-11-26.
- *The knot-free configuration is an atom in the engine too.* With knots in ℝ, k = 0 is a single configuration and a death lands on one of finitely many configurations with positive probability, not a density. So the probability of reaching ∅ along deaths is a finite product, and the minorization for the real chain reduces to a lower bound on the death acceptance over the support. Whether the engine's acceptance is bounded below there has not been examined; with it, uniform ergodicity would follow from Theorem 16.2.4 as a cited premise.
- *The law of large numbers* (Theorems 17.0.1 and 17.1.7): for a positive Harris chain the averages of every π-integrable g converge almost surely from every start, and under V-uniform ergodicity the asymptotic variance γ² = E_π[ḡ(Φ₀)²] + 2·Σ_k E_π[ḡ(Φ₀)ḡ(Φ_k)] is finite. This is the premise behind estimating posterior probabilities by draw frequencies. A finite form with a rate follows from S99a and has no Lean statement here: for |g| ≤ G and an admitted start, the mean-square error of the average of n draws is at most 8·G²·r/(δ·n).
- *Corrected readings.* `errata.md` items 73, 77 and 78: the conclusions "n^(−1/2)·S_n(g) → 0" in chapter 17 need g centred.

**Levin and Peres, beyond Theorem 4.9.** `codices/Levin2019` holds chapters 4, 9, 10, 12, 13, 15, 17, 18 and 20 of *Markov Chains and Mixing Times*, with no errata file. Asked about by the user on 2026-11-26. Read that day: § 4.4, § 12.7, § 13.2 to § 13.4.

- *The contraction form of S99a is § 4.4.* d̄(t), the largest total-variation distance between two starts, satisfies d(t) ≤ d̄(t) ≤ 2·d(t) (Lemma 4.10) and is submultiplicative (Lemma 4.11). This is the any-measure form asked of the chip for the closers stage.
- *Flows are a Dirichlet form.* For a reversible kernel, ℰ(f) = ½·Σ_{x,y} (f(x) − f(y))²·π(x)·P(x, y) = ⟨(I − P)f, f⟩_π (Lemma 13.6), and the spectral gap is the least ℰ(f)/Var_π(f) (Lemma 13.7, Remark 13.8). π(x)·P(x, y) is S62's flow. So S101's order by flow is an order of Dirichlet forms, and a Poincaré constant for the kernel with the smaller flows serves the one with the larger (§ 13.3, Lemma 13.18 at equal targets). This is the comparison of variances that S101 left out, in a form that needs no fundamental matrix.
- *What that says of the schedule.* S101c orders the birth and death flows only; the prior-aware schedule moves the unused mass to relocation, so the two Dirichlet forms are not ordered. On functions of the knot count alone relocation contributes nothing, and there the order holds. That is the exact content of the docstring's "does not speed dimension mixing".
- *The bottleneck bound* (Theorem 13.10, the upper half): the gap is at most Q(S, Sᶜ)/(π(S)·π(Sᶜ)) for every set S. A posterior with two regions joined by little flow has a small gap whatever the moves, which is the reason for the ladder.
- *An explicit gap from the paths of S96* (Corollary 13.21, canonical paths): with a path chosen for every pair of states, the gap is at least 1/B, B the largest ratio of the load on an edge, Σ π(x)·π(y)·|Γ_xy| over the pairs whose path uses it, to its flow. For the paths through the knot-free configuration every path has at most 2·|C| edges, so the gap is at least Q_min/(2·|C|), Q_min the smallest birth or death flow on the support. The minorization's δ is exponentially small in |C|; this is linear in it.
- *Averages with the gap* (§ 12.7): for a reversible chain started from π and f of mean zero, E_π[(Σ_{s<t} f(X_s))²] ≤ 2·t·E_π(f²)/γ (Lemma 12.22, (12.31)), and Theorem 12.21 turns it into a number of draws. With g solving (I − P)g = f, the asymptotic variance is 2·⟨f, g⟩_π − ‖f‖² ≤ (2/γ − 1)·‖f‖². These are the sharp companions of S102, for the reversible single chain only: the deterministic even-odd scan is not reversible.
- *Checked outside Lean.* A seeded sweep over 293 birth and death chains on the subsets of three candidates, each with a random family closed under subsets and a random target: the canonical-path bound, the bound Q_min/(2·|C|), the bottleneck bound over every set, (12.31) for t up to 12, and the bound on the asymptotic variance all hold to rounding. The canonical-path bound is attained.
- *Posed 2026-11-26 as S103 to S106,* at the user's direction, in the [Dirichlet form and Poincaré brief](dirichlet-form-and-poincare-statements-brief.md). Each is stated on a Poincaré constant, c·Var ≤ ℰ, with no eigenvalue: the identification of the largest such constant with the gap (Lemma 13.7) is left unposed. (12.31) is reached through the Poisson equation, which gives an exact identity for the sum of the autocovariances and, with no constant at all, the bound (t − 1)·σ² + ‖f‖². Two parts go beyond the source: the canonical-path bound with the loads counted, a flow out of u against the mass above u, and a floor on the asymptotic variance, σ² ≥ ‖f‖²·(2·‖f‖²/ℰ(f) − 1), which at an indicator is the cost of a bottleneck in draws. A second sweep, over 291 chains on the forms as posed, is recorded in the brief. All four were proved the same day, in `DirichletForm.lean`, `Bottleneck.lean`, `CanonicalPaths.lean` and `PoincareVariance.lean` under `Enthymemata/ReversibleJump/`, with every part closed and no counterexample to the parts that go beyond the source. The leftovers were posed the same day as S115 to S119 in the [follow-ups brief](follow-ups-and-levin-peres-statements-brief.md): Theorem 12.21 as a probability, the gap as an eigenvalue (Lemma 13.7), the lower half of Theorem 13.10 by a median in place of the eigenfunction, Theorem 12.4's content through a Poincaré constant of the two-step kernel, and Theorem 12.5's content at any eigenpair. S120 there, the scan's rate in L² by tensorization, is proposed and waits on the user.
- Not used: Theorems 12.4 and 12.5 (mixing time against relaxation time), which need the spectral decomposition and the absolute gap; Corollary 12.13 on product chains, since the engine's rungs step at once and exchange; chapters 9, 10, 17, 18 and 20. Chapter 15 is the Ising model and belongs with the clustering work.

**Batch 261127: two spline papers.** Both now sit in `compendia/splines`, moved from `compendia/batch`, the landing folder, after they were read there; their errata are still listed in `compendia/batch/errata copy.md`. When read, `compendia/batch` held six papers as folders; two were on splines. Pointed out by the user on 2026-11-26; the batch carries the label 261127 in its errata file. Its `inventory.jsonl` is stale, listing one paper that is not in the folder. `errata copy.md` is the current errata file ("Batch 261127"), with 10 items for the first paper below and 9 for the second, also marked inline. The other four papers (AmbientGAN, joint embedding with sparse regression, temporal coherence, pseudo-Gray coding) are not on splines and were not read.

*Yuan, Chen and Zhou (2013), "Adaptive B-spline knot selection using multi-resolution basis set"* (IIE Transactions 45). A frequentist selector: a Lasso over B-splines from several dyadic resolution levels, then the union of the selected functions' defining knots, then greedy deletion of knots against the noise variance. It compares with Miyata and Shen's adaptive free-knot splines, a genetic algorithm with parallel tempering, and with Schwetlick, Jupp and de Boor. It does not cite BARS.
- *Nested spaces* (Appendix A, property 5): a knot vector contained in another gives a subspace. S95 and S113 are the one-knot form; the statement about spaces is not in Lean.
- *The space identifies its knots* (Lemma A1): Π_{u₂} ⊆ Π_{u₁} exactly when u₂ ⊆ u₁ with multiplicities. The converse rests on a member that is exactly p − r times differentiable at a knot of multiplicity r. No Lean statement. It is what makes two knot configurations two models.
- *Corrected readings.* Lemma 1 is false as printed (erratum 4): the span of a selection of B-splines need not be a whole spline space, as (1 − t)³ alone shows, whose span does not hold the constant 1. What survives is the inclusion Π_Ω ⊆ Π_{u_B}, which is the first half of Theorem 1's proof. Theorem 1's "u_L ⊆ u_B" then reads: every member of Π_Ω is smooth off u_B. Erratum 9: Lemma A1's proof concludes m < n where it shows m ≤ n. Erratum 1: the degree-zero functions need half-open spans, as the Lean `bspline` has them. Errata 5 and 6: the training error's cross term is dropped, and the pruning rule's stopping test is reversed.
- *For the candidate set.* The union of the levels' knots is a dyadic grid. That is one concrete choice of S97's finite candidate set. Recorded as a fact only.

*Dadi, Aziznejad and Unser (2020), "Generating sparse stochastic processes using matched splines"* (IEEE TSP). Processes that solve Ls = w for a Lévy white noise w, generated through compound-Poisson innovations and the B-spline matched to L.
- *A free-knot spline is a generalized Poisson process.* For w = Σ A_k·δ(· − τ_k) with Poisson impulse locations, s = p₀ + Σ A_k·ρ_L(· − τ_k), ρ_L the Green's function. At L = Dᵐ, ρ_L = t₊^{m−1}/(m − 1)!: a spline of order m with simple knots at the impulses, whose (m − 1)-th derivative jumps by A_k. On an interval the impulses are a Poisson number of points, uniform given the count, which is the BARS prior on knots under its Poisson count prior. The coefficient law differs: BARS puts the unit-information prior on the B-spline coefficients; the innovation model puts independent amplitudes on the jumps.
- *The truncated-power form.* S125a (`knot_expansion`) is the expansion at one knot. The global form, a leftmost polynomial plus one truncated power per simple knot, is not in Lean; nor is the count of the space's coordinates, m + K.
- *The B-spline as a localized Green's function,* β = L_d{ρ_L}: at L = Dᵐ the m-th difference of the truncated power, Schumaker's divided-difference definition on a uniform grid. Lean's `bspline` is the recurrence; the identity between the two is not stated.
- *Second moments* (Propositions 1 and 2): E⟨φ₁, w⟩⟨φ₂, w⟩ = σ_w²·⟨φ₁, φ₂⟩, and the compound-Poisson innovation of rate n with amplitudes of variance σ_w²/n has the same σ_w². So a free-knot spline process with many small jumps has, at every n, the covariance of the Gaussian process with the same operator, the smoothing prior. The laws meet only in the limit n → ∞.
- *Corrected readings.* Erratum 9: Proposition 2's proof claims equality in law of the compound-Poisson variable and the target at finite n. It is false, since the compound-Poisson variable has an atom at zero; the two moments it needs do agree. Erratum 2: the n-th root of Gamma(α, β) in the paper's parametrization is Gamma(α, β/n). Erratum 4: the filter's frequency response mixes e^{−jωm} and e^{−jωh}. Erratum 7: the density of an observation need not exist.
- *S92's citation is still unread.* The paper gives the intensity of the impulse process, λ per unit length, for the prior. S92's intensity is of pooled posterior peaks and cites Daley and Vere-Jones.

**Still waiting.** The Daley and Vere-Jones codex holds chapters 6 to 8, without the chapter that defines the intensity measure, so S92's citation is unread. `codices/MeynTweedie2005` is there for Theorem 17.0.1 and was not opened.

### To convert

Asked of the user on 2026-11-24, who converts PDFs to markdown. Items 4 and 5 are held as markdown since 2026-11-25 (above). In order of need:

1. Edelsbrunner and Harer: VII.1 and VII.3 (pages 190–197 and 204–210 of the PDF file), then VIII.1 and VIII.2 (pages 222–234).
2. Dey and Wang: § 4.5 (pages 129–134 of the PDF file), and § 7.1 (pages 185–186).
3. Ghosal and van der Vaart, Appendix E, its splines part.
4. Cohen-Steiner, Edelsbrunner and Harer: its hypotheses are read (above). § 3 is wanted only if stability is to be proved on lists and not cited.
5. Tierney (1998). S62 and S64 are posed pointwise and do not wait on it.

Yoo and Ghosal is arXiv 1411.6716, so its TeX can be procured. The gauntlet items already have TeX.

### Not held

From memory, and not found in either root by title.

- **For the bridge.** De Boor and Höllig (1987), *B-splines without divided differences*: the Supplement names it ([BooH87]) as the development of every B-spline property from the recursion. De Boor's *Practical Guide* is not held either.
- **For root finding in B-form.** Mørken and Reimers (2007), zeros of splines from the control polygon with knot insertion; Grandine (1989).
- **For enclosures.** Reif (2000), Lutterkort and Peters, and Peters and Wu, which are the Supplement's citations; Sederberg and Nishita (1990) on Bézier clipping.
- **For degree-1 surfaces.** Carr, Snoeyink and Axen (2003) on contour trees; Nielson and Hamann (1991) on the bilinear cell's saddle.
- **For posterior probabilities of features.** Chaudhuri and Marron (1999), SiZer; Erästö and Holmström (2005), its Bayesian form; Bauer, Munk, Sieling and Wardetzky (2017), modes of one-dimensional signals by persistence; Gasser and Kneip (1995).
- **For the sampler.** Nothing is missing: Green (1995) and DiMatteo, Genovese and Kass (2001) are held as markdown in the BARS compendium (above), outside both inventoried roots.

### The inventories

- `gauntlet/mapper` and `gauntlet/ph-zigzag` are fully populated: 9 and 11 papers, each with its PDF, TeX and manifest. Their inventory records carry a null title, no authors and a null abstract, so a search of the inventories skips all 20. The first scan here missed them for that reason, and the user pointed the zigzag shelf out. Their titles above come from the TeX sources and the PDFs' first pages.
- `PDFs/inventory.jsonl` repeats `PDFs/Bayesian.jsonl`.
- `D:\aghado01\bibliotecha\inventory.jsonl` (2026-11-25) is a third root: 22 codices, 20 compendium papers in six topics, and four corpus items, each with title, authors and DOI. Of the conversions asked for, it holds the stability paper and Tierney; Edelsbrunner and Harer, Dey and Wang, and Ghosal and van der Vaart's Appendix E are not in it.

## What it changes

1. **S52.** State the carrier as Definition 4.1: an order, a multiplicity for each break, half-open pieces, right derivatives. A2 is then Theorem 4.49.
2. **S53.** Count a flat span as Definition 4.46 does. Add the global bound from Theorem 4.53 beside B1.6. B4.3 goes through Theorem 4.50.
3. **S65.** Cite (4.19) and (4.40), and state the mass for every column.
4. **The theory brief's reading list.** Its rows for A4 to A6, A8, variation diminishing, zeros of splines and the Markov-type bound are held in Schumaker.
5. **The bridge** is smaller than the main session estimated. With the recursion as the definition, positivity, support, partition of unity, the derivative formula and the end form are short inductions. Linear independence, and that the B-splines span the space, are longer, and the readout does not need them: it needs only that a B-spline combination lies in the carrier.

**For the code.** These are engine questions and not Lean ones. Each would be an entry beside what exists.
- Both of `SplineExtrema`'s paths rebuild a span's polynomial from evaluations of the spline (`InteriorCriticalParameters`): four of them in closed form for degree ≤ 3, and a Vandermonde solve on equally spaced nodes above that (`InterpolatingMonomialCoeffs`, `SolveLinear`). Algorithm 5.15 gives the span's Taylor coefficients from the derivative recursion, with no interpolation and no solve.
- The derivative readouts need (5.15). The theory brief found no code computing it on 2026-11-13.
- The sign changes of the differenced coefficients bound a draw's peak count, as a cheap check.
