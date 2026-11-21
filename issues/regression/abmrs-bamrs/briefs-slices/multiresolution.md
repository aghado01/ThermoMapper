
## Multiresolution: a separate candidate

The docs' mistaken expansion points at a real successor. A multiresolution spline refines locally: hierarchical B-splines and their truncated form, locally refined splines, T-splines, and multilevel B-spline approximation. I name these from memory (Forsey and Bartels 1988; Giannelli, Jüttler and Speleers 2012; Dokken and co-authors 2013; Sederberg and co-authors 2003; Lee, Wolberg and Shin 1997). None is held, and a Bayesian free-refinement version wants a prior-work survey before any design.

- **What it would fix.** Three of the items above: a refinement adds a few columns where the data ask, not a slice (item 1); refinement stays where the data are, which eases the corner rule (item 2); and a steep transition is paid for where it is, not across the box (item 4). The preprint's own closing remark points the same way: the domain must be a box, and "a flexible multivariate spline" in place of the tensor product is its suggested remedy.
- **What it would reuse.** Each basis function is still a product of one-variable B-splines, so the face-splitting rows, the collapsed block, the reversible-jump chain and the readouts all serve. Its moves refine and coarsen cells, closer to BASS's term births and deaths than to knot moves.
- **What it would cost.** The Gram loses its band, the basis needs a linear-independence rule (truncation supplies one), and the structure prior becomes a prior over refinement trees.
- **A one-variable member exists too:** nested dyadic knots on a curve.
- **Naming.** Both models would abbreviate with M and R. BAMRS stays with the multivariate engine, to match its source; the multiresolution one takes a name when it is real.