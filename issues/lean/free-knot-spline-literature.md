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

### To convert

Asked of the user on 2026-11-24, who converts PDFs to markdown. In order of need:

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
