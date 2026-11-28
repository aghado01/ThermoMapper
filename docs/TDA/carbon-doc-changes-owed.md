Doc changes owed (for the next docs/ batch)
docs/TDA/PersistentHomology.md: Remove the Bottleneck unimplemented caveat, the N ≤ 2954 32-bit colex overflow caveat, the LazyRipsFiltration sorted-CSR requirement, and the seed = 0 EffectiveResistanceWeights throw caveat; document SimplicialFiltration.GetOrientedBoundary and the TDA.Ph.Spectral wing (PersistentGraphLaplacian, PersistentLaplacian).
docs/TDA/ZigzagPersistence.md: Remove the caveats on ZigzagBarcodeNaive/ZigzagMapBarcode/StrongCollapseZigzag looping at default maxDimension, DynamicMsf failing on parallel edges/self-loops, and GraphZigzag 
𝐻
0
H
0
	​

 representatives rejecting vertex re-entry; document GraphFrameZigzag.BuildRelativeQuotient and ConditionedFiltration.BuildRelativeGraphSweep.
docs/TDA/Mapper.md: Remove the UniformCover stretched-last-bin caveat and the FiedlerVectorFilter seed = 0 throw caveat at 
𝑛
≥
256
n≥256.
docs/Graphs/SpectralGraphs.md / docs/Maths/LinearAlgebra.md: Document weighted MagneticLaplacianOperator, the EffectiveResistance.TailConverged multi-component behavior, and Maths.LinAlg.ConjugateGradient (Solve and SolveLeastSquares).


Doc changes owed
docs/TDA/Filtration.md (or docs/TDA/PersistentHomology.md): Document FlagComplex.Cliques / CliquesFromEdges, arbitrary maxDimension support in RipsFiltration.GraphRips and LazyRipsFiltration, FullRips IDistanceMetric + EnclosingRadius / BuildAtEnclosingRadius, and FiltrationWeights.EffectiveResistance.
docs/Graphs/Spectral.md (or docs/Graphs/GraphConstruction.md): Document EffectiveResistance.ComputeEdgeWeights, EffectiveResistance.ComputePair, EffectiveResistanceMode (Auto / Exact / JohnsonLindenstrauss), and EffectiveResistanceOptions (grounded DenseCholesky below ExactComponentMaxNodes and Spielman–Srivastava Rademacher JL + Jacobi-PCG above it).