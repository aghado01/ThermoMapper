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

From memory. None of these is held or checked, apart from what the Supplement itself names.

- **For the bridge.** De Boor and Höllig (1987), *B-splines without divided differences*: the Supplement names it ([BooH87]) as the development of every B-spline property from the recursion.
- **For root finding in B-form.** Mørken and Reimers (2007), zeros of splines from the control polygon with knot insertion; Grandine (1989).
- **For enclosures.** Reif (2000), and Lutterkort and Peters, and Peters and Wu, which are the Supplement's citations; Sederberg and Nishita (1990) on Bézier clipping.
- **For prominence and the window's ends.** Cohen-Steiner, Edelsbrunner and Harer on extended persistence, which pairs the global maximum with the global minimum and may be the established name for the "closed end" convention; Edelsbrunner and Harer's book for the elder rule. Dey and Wang is on the shelf.
- **For degree-1 surfaces.** Carr, Snoeyink and Axen (2003) on contour trees; Nielson and Hamann (1991) on the bilinear cell's saddle.
- **For posterior probabilities of features.** Chaudhuri and Marron (1999), SiZer; Erästö and Holmström (2005), its Bayesian form; Bauer, Munk, Sieling and Wardetzky (2017), modes of one-dimensional signals by persistence.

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
