// src/tda/ph/spectral/PersistentLaplacian.cs
#nullable enable
using System;
using System.Collections.Generic;
using Maths.LinAlg;

namespace TDA.Ph.Spectral;

/// <summary>
/// Dense and spectral summary of the degree-<c>q</c> persistent Laplacian pair
/// <c>(Δ_{q,up}^(a,b), Δ_{q,down}^(a))</c> for <c>K_a ↪ K_b</c> over <c>ℝ</c>.
/// </summary>
public sealed class PersistentLaplacianResult
{
    public int Dimension { get; }
    public int ChainDimension => UpEigenvalues.Length;

    /// <summary>Symmetric PSD up-persistent Laplacian <c>Δ_{q,up}^(a,b)</c> on <c>C_q(K_a)</c>.</summary>
    public double[,] UpMatrix { get; }

    /// <summary>Symmetric PSD down-persistent Laplacian <c>Δ_{q,down}^(a)</c> on <c>C_q(K_a)</c>.</summary>
    public double[,] DownMatrix { get; }

    /// <summary>Ascending eigenvalues of <see cref="UpMatrix"/>.</summary>
    public double[] UpEigenvalues { get; }

    /// <summary>Ascending eigenvalues of <see cref="DownMatrix"/>.</summary>
    public double[] DownEigenvalues { get; }

    /// <summary>Ascending eigenvalues of the full persistent Laplacian <c>Δ_q^(a,b) = Δ_{q,up}^(a,b) + Δ_{q,down}^(a)</c>.</summary>
    public double[] FullEigenvalues { get; }

    /// <summary>Persistent Betti number over <c>ℝ</c>: <c>β_q^(a,b) = dim ker(Δ_q^(a,b))</c>.</summary>
    public int PersistentBetti { get; }

    /// <summary>Smallest positive eigenvalue of <see cref="UpMatrix"/> (<c>0</c> if <c>Δ_{q,up}^(a,b) = 0</c>).</summary>
    public double SmallestPositiveUpEigenvalue { get; }

    /// <summary>Smallest positive eigenvalue of <see cref="DownMatrix"/> (<c>0</c> if <c>Δ_{q,down}^(a) = 0</c>).</summary>
    public double SmallestPositiveDownEigenvalue { get; }

    /// <summary>Smallest positive eigenvalue of <c>Δ_q^(a,b)</c> (<c>0</c> if <c>Δ_q^(a,b) = 0</c>).</summary>
    public double HarmonicSpectralGap { get; }

    internal PersistentLaplacianResult(
        int dimension,
        double[,] upMatrix,
        double[,] downMatrix,
        double[] upEigenvalues,
        double[] downEigenvalues,
        double[] fullEigenvalues,
        int persistentBetti,
        double smallestPositiveUp,
        double smallestPositiveDown,
        double harmonicGap)
    {
        Dimension = dimension;
        UpMatrix = upMatrix;
        DownMatrix = downMatrix;
        UpEigenvalues = upEigenvalues;
        DownEigenvalues = downEigenvalues;
        FullEigenvalues = fullEigenvalues;
        PersistentBetti = persistentBetti;
        SmallestPositiveUpEigenvalue = smallestPositiveUp;
        SmallestPositiveDownEigenvalue = smallestPositiveDown;
        HarmonicSpectralGap = harmonicGap;
    }
}

/// <summary>
/// Matrix-free degree-<c>q</c> up-persistent Laplacian <c>Δ_{q,up}^(a,b) = D_K (I − D_Iᵀ (D_I D_Iᵀ)⁺ D_I) D_Kᵀ</c>
/// as an <see cref="ILinearOperator"/> for <see cref="LOBPCG"/>. Evaluates the interior projection
/// <c>min_y ‖D_Iᵀ y − D_Kᵀ x‖₂</c> via Hestenes–Stiefel CGLS (<see cref="ConjugateGradient.SolveLeastSquares"/>)
/// without forming <c>D_I D_Iᵀ</c> or dense Schur complements.
/// </summary>
public sealed class PersistentUpLaplacianOperator : ILinearOperator
{
    private readonly int _nK;
    private readonly int _mUp;
    private readonly SparseSignedMatrix _dK;       // nK x mUp
    private readonly InteriorCoboundaryOp? _dIT;   // mUp x nI (null when nI == 0 or mUp == 0)
    private readonly int _cglsMaxIter;
    private readonly double _cglsTol;

    internal PersistentUpLaplacianOperator(
        int nK,
        int nI,
        int mUp,
        SparseSignedMatrix dK,
        SparseSignedMatrix dI,
        int cglsMaxIter,
        double cglsTol)
    {
        _nK = nK;
        _mUp = mUp;
        _dK = dK;
        _cglsMaxIter = cglsMaxIter;
        _cglsTol = cglsTol;
        _dIT = (nI > 0 && mUp > 0 && dI.NonZeros > 0) ? new InteriorCoboundaryOp(dI) : null;
    }

    public int Dimension => _nK;

    public void Apply(ReadOnlySpan<double> block, Span<double> result, int columns)
    {
        if (_nK == 0 || columns <= 0)
            return;

        if (_mUp == 0 || _dK.NonZeros == 0)
        {
            result.Slice(0, _nK * columns).Clear();
            return;
        }

        var u = new double[_mUp];
        var y = _dIT is not null ? new double[_dIT.Columns] : Array.Empty<double>();
        var proj = _dIT is not null ? new double[_mUp] : Array.Empty<double>();

        for (int c = 0; c < columns; c++)
        {
            ReadOnlySpan<double> xCol = block.Slice(c * _nK, _nK);
            Span<double> outCol = result.Slice(c * _nK, _nK);

            // u = D_K^T * xCol in C_{q+1}(K_b)
            _dK.MultiplyTranspose(xCol, u);

            if (_dIT is null)
            {
                _dK.Multiply(u, outCol);
            }
            else
            {
                // proj = (I - D_I^T (D_I^T)^+) u ∈ ker(D_I)
                ConjugateGradient.SolveLeastSquares(
                    _dIT, u, y, proj, maxIterations: _cglsMaxIter, tolerance: _cglsTol);
                _dK.Multiply(proj, outCol);
            }
        }
    }

    private sealed class InteriorCoboundaryOp : IRectangularOperator
    {
        private readonly SparseSignedMatrix _dI; // nI x mUp; M = D_I^T is mUp x nI

        public InteriorCoboundaryOp(SparseSignedMatrix dI) => _dI = dI;
        public int Rows => _dI.Cols;
        public int Columns => _dI.Rows;

        public void Apply(ReadOnlySpan<double> x, Span<double> y) => _dI.MultiplyTranspose(x, y);
        public void ApplyTranspose(ReadOnlySpan<double> y, Span<double> x) => _dI.Multiply(y, x);
    }
}

/// <summary>
/// Matrix-free degree-<c>q</c> down-persistent Laplacian <c>Δ_{q,down}^(a) = (∂_q^{K_a})ᵀ ∂_q^{K_a}</c>
/// on <c>C_q(K_a)</c>.
/// </summary>
public sealed class PersistentDownLaplacianOperator : ILinearOperator
{
    private readonly int _nK;
    private readonly int _mDown;
    private readonly SparseSignedMatrix _bK; // mDown x nK

    internal PersistentDownLaplacianOperator(int nK, int mDown, SparseSignedMatrix bK)
    {
        _nK = nK;
        _mDown = mDown;
        _bK = bK;
    }

    public int Dimension => _nK;

    public void Apply(ReadOnlySpan<double> block, Span<double> result, int columns)
    {
        if (_nK == 0 || columns <= 0)
            return;

        if (_mDown == 0 || _bK.NonZeros == 0)
        {
            result.Slice(0, _nK * columns).Clear();
            return;
        }

        var work = new double[_mDown];
        for (int c = 0; c < columns; c++)
        {
            ReadOnlySpan<double> xCol = block.Slice(c * _nK, _nK);
            Span<double> outCol = result.Slice(c * _nK, _nK);
            _bK.Multiply(xCol, work);
            _bK.MultiplyTranspose(work, outCol);
        }
    }
}

/// <summary>
/// Higher-degree simplicial persistent Laplacians over <c>ℝ</c> (Mémoli–Wan–Wang; Wei–Wei;
/// Wolf–Fan–Monod). Decomposes <c>Δ_q^(a,b)</c> for <c>K_a ↪ K_b</c> into its monotone,
/// filtration-stable up-component <c>Δ_{q,up}^(a,b)</c> and down-component <c>Δ_{q,down}^(a)</c>,
/// whose images are mutually orthogonal (<c>Δ_{q,down}^(a) · Δ_{q,up}^(a,b) = 0</c>) and whose
/// joint kernel dimension equals the <c>ℝ</c>-coefficient persistent Betti number <c>β_q^(a,b)</c>.
/// </summary>
public static class PersistentLaplacian
{
    private const double ZeroEigenTolerance = 1e-8;

    /// <summary>
    /// Builds the matrix-free up-persistent Laplacian operator <c>Δ_{q,up}^(a,b)</c> on <c>C_q(K_a)</c>
    /// for <c>birthA ≤ birthB</c>.
    /// </summary>
    public static PersistentUpLaplacianOperator CreateUpOperator(
        SimplicialFiltration filtration,
        int dimension,
        double birthA,
        double birthB,
        int cglsMaxIterations = 1000,
        double cglsTolerance = 1e-11)
    {
        ArgumentNullException.ThrowIfNull(filtration);
        if (dimension < 0) throw new ArgumentOutOfRangeException(nameof(dimension));
        if (birthB < birthA) throw new ArgumentException("birthB must be >= birthA.", nameof(birthB));

        PartitionPair(filtration, dimension, birthA, birthB, out var dK, out var dI, out _, out int nK, out int nI, out int mUp, out _);
        return new PersistentUpLaplacianOperator(nK, nI, mUp, dK, dI, cglsMaxIterations, cglsTolerance);
    }

    /// <summary>
    /// Builds the matrix-free down-persistent Laplacian operator <c>Δ_{q,down}^(a)</c> on <c>C_q(K_a)</c>.
    /// </summary>
    public static PersistentDownLaplacianOperator CreateDownOperator(
        SimplicialFiltration filtration,
        int dimension,
        double birthA)
    {
        ArgumentNullException.ThrowIfNull(filtration);
        if (dimension < 0) throw new ArgumentOutOfRangeException(nameof(dimension));

        PartitionPair(filtration, dimension, birthA, birthA, out _, out _, out var bK, out int nK, out _, out _, out int mDown);
        return new PersistentDownLaplacianOperator(nK, mDown, bK);
    }

    /// <summary>
    /// Computes the exact dense up-, down-, and full persistent Laplacians and their spectra
    /// for <c>K_a ↪ K_b</c> in homological degree <paramref name="dimension"/>.
    /// </summary>
    public static PersistentLaplacianResult Compute(
        SimplicialFiltration filtration,
        int dimension,
        double birthA,
        double birthB,
        double zeroTolerance = ZeroEigenTolerance)
    {
        ArgumentNullException.ThrowIfNull(filtration);
        if (dimension < 0) throw new ArgumentOutOfRangeException(nameof(dimension));
        if (birthB < birthA) throw new ArgumentException("birthB must be >= birthA.", nameof(birthB));

        PartitionPair(
            filtration,
            dimension,
            birthA,
            birthB,
            out SparseSignedMatrix dK,
            out SparseSignedMatrix dI,
            out SparseSignedMatrix bK,
            out int nK,
            out int nI,
            out int mUp,
            out int mDown);

        var up = new double[nK, nK];
        var down = new double[nK, nK];
        if (nK == 0)
        {
            return new PersistentLaplacianResult(
                dimension, up, down, Array.Empty<double>(), Array.Empty<double>(), Array.Empty<double>(), 0, 0.0, 0.0, 0.0);
        }

        // Down matrix: B_K^T * B_K
        if (mDown > 0 && bK.NonZeros > 0)
            bK.GramColumns(down);

        // Up matrix: D_K D_K^T - (D_K D_I^T) (D_I D_I^T)^+ (D_I D_K^T)
        if (mUp > 0 && dK.NonZeros > 0)
        {
            dK.GramRows(up);
            if (nI > 0 && dI.NonZeros > 0)
            {
                var lII = new double[nI, nI];
                dI.GramRows(lII);

                var lKI = new double[nK, nI];
                SparseSignedMatrix.MultiplyRowInnerProducts(dK, dI, lKI);

                IReadOnlyList<EigenPair> pairsII = SpectralMath.BottomK(lII, nI);
                var pinvII = new double[nI, nI];
                foreach (EigenPair p in pairsII)
                {
                    if (p.Lambda <= 1e-11) continue;
                    double inv = 1.0 / p.Lambda;
                    for (int i = 0; i < nI; i++)
                        for (int j = 0; j < nI; j++)
                            pinvII[i, j] += inv * p.Vector[i] * p.Vector[j];
                }

                for (int r = 0; r < nK; r++)
                {
                    for (int s = r; s < nK; s++)
                    {
                        double sub = 0.0;
                        for (int i = 0; i < nI; i++)
                        {
                            if (lKI[r, i] == 0.0) continue;
                            double tmp = 0.0;
                            for (int j = 0; j < nI; j++)
                                tmp += pinvII[i, j] * lKI[s, j];
                            sub += lKI[r, i] * tmp;
                        }

                        double val = up[r, s] - sub;
                        up[r, s] = val;
                        up[s, r] = val;
                    }
                }
            }
        }

        var full = new double[nK, nK];
        for (int i = 0; i < nK; i++)
            for (int j = 0; j < nK; j++)
                full[i, j] = up[i, j] + down[i, j];

        double[] upEvals = ExtractAscendingSpectrum(up, nK);
        double[] downEvals = ExtractAscendingSpectrum(down, nK);
        double[] fullEvals = ExtractAscendingSpectrum(full, nK);

        int betti = 0;
        foreach (double lam in fullEvals)
            if (lam <= zeroTolerance)
                betti++;

        return new PersistentLaplacianResult(
            dimension,
            up,
            down,
            upEvals,
            downEvals,
            fullEvals,
            betti,
            FirstAbove(upEvals, zeroTolerance),
            FirstAbove(downEvals, zeroTolerance),
            FirstAbove(fullEvals, zeroTolerance));
    }

    private static double[] ExtractAscendingSpectrum(double[,] sym, int n)
    {
        IReadOnlyList<EigenPair> pairs = SpectralMath.BottomK(sym, n);
        var evals = new double[n];
        for (int i = 0; i < n; i++)
            evals[i] = Math.Max(0.0, pairs[i].Lambda);
        return evals;
    }

    private static double FirstAbove(double[] sorted, double tol)
    {
        for (int i = 0; i < sorted.Length; i++)
            if (sorted[i] > tol)
                return sorted[i];
        return 0.0;
    }

    private static void PartitionPair(
        SimplicialFiltration filtration,
        int q,
        double birthA,
        double birthB,
        out SparseSignedMatrix dK,
        out SparseSignedMatrix dI,
        out SparseSignedMatrix bK,
        out int nK,
        out int nI,
        out int mUp,
        out int mDown)
    {
        int total = filtration.Count;
        var mapQm1 = new int[total];
        var mapQInK = new int[total];
        var mapQInI = new int[total];
        Array.Fill(mapQm1, -1);
        Array.Fill(mapQInK, -1);
        Array.Fill(mapQInI, -1);

        var qInKIndices = new List<int>();
        var qPlus1Indices = new List<int>();

        nK = 0;
        nI = 0;
        mDown = 0;

        for (int idx = 0; idx < total; idx++)
        {
            double birth = filtration.GetBirth(idx);
            if (birth > birthB) continue;

            int dim = filtration.GetDimension(idx);
            if (q > 0 && dim == q - 1 && birth <= birthA)
            {
                mapQm1[idx] = mDown++;
            }
            else if (dim == q)
            {
                if (birth <= birthA)
                {
                    mapQInK[idx] = nK++;
                    qInKIndices.Add(idx);
                }
                else
                {
                    mapQInI[idx] = nI++;
                }
            }
            else if (dim == q + 1)
            {
                qPlus1Indices.Add(idx);
            }
        }

        mUp = qPlus1Indices.Count;

        // Build B_K (mDown x nK): columns are q-simplices in K_a, rows are (q-1)-simplices in K_a.
        var bkEntries = new List<(int Row, int Col, sbyte Sign)>();
        if (q > 0 && mDown > 0 && nK > 0)
        {
            for (int col = 0; col < qInKIndices.Count; col++)
            {
                int sIdx = qInKIndices[col];
                foreach (var (faceIdx, sign) in filtration.GetOrientedBoundary(sIdx))
                {
                    int row = mapQm1[faceIdx];
                    if (row >= 0)
                        bkEntries.Add((row, col, sign));
                }
            }
        }
        bK = SparseSignedMatrix.FromEntries(mDown, nK, bkEntries);

        // Build D_K (nK x mUp) and D_I (nI x mUp): columns are (q+1)-simplices in K_b, rows are q-simplices in K_a vs K_b \ K_a.
        var dkEntries = new List<(int Row, int Col, sbyte Sign)>();
        var diEntries = new List<(int Row, int Col, sbyte Sign)>();
        if (mUp > 0 && (nK > 0 || nI > 0))
        {
            for (int col = 0; col < mUp; col++)
            {
                int sIdx = qPlus1Indices[col];
                foreach (var (faceIdx, sign) in filtration.GetOrientedBoundary(sIdx))
                {
                    int rk = mapQInK[faceIdx];
                    if (rk >= 0)
                        dkEntries.Add((rk, col, sign));
                    else
                    {
                        int ri = mapQInI[faceIdx];
                        if (ri >= 0)
                            diEntries.Add((ri, col, sign));
                    }
                }
            }
        }

        dK = SparseSignedMatrix.FromEntries(nK, mUp, dkEntries);
        dI = SparseSignedMatrix.FromEntries(nI, mUp, diEntries);
    }
}

/// <summary>Compact CSR/CSC signed incidence matrix with ±1 entries.</summary>
internal sealed class SparseSignedMatrix
{
    public int Rows { get; }
    public int Cols { get; }
    public int NonZeros => _colIndices.Length;

    private readonly int[] _rowPtr;
    private readonly int[] _colIndices;
    private readonly sbyte[] _signs;

    private SparseSignedMatrix(int rows, int cols, int[] rowPtr, int[] colIndices, sbyte[] signs)
    {
        Rows = rows;
        Cols = cols;
        _rowPtr = rowPtr;
        _colIndices = colIndices;
        _signs = signs;
    }

    public static SparseSignedMatrix FromEntries(int rows, int cols, List<(int Row, int Col, sbyte Sign)> entries)
    {
        var rowPtr = new int[rows + 1];
        if (rows == 0 || cols == 0 || entries.Count == 0)
            return new SparseSignedMatrix(rows, cols, rowPtr, Array.Empty<int>(), Array.Empty<sbyte>());

        entries.Sort((a, b) =>
        {
            int cmp = a.Row.CompareTo(b.Row);
            return cmp != 0 ? cmp : a.Col.CompareTo(b.Col);
        });

        int nnz = entries.Count;
        var colIdx = new int[nnz];
        var signs = new sbyte[nnz];
        for (int k = 0; k < nnz; k++)
        {
            var (r, c, s) = entries[k];
            rowPtr[r + 1]++;
            colIdx[k] = c;
            signs[k] = s;
        }

        for (int r = 0; r < rows; r++)
            rowPtr[r + 1] += rowPtr[r];

        return new SparseSignedMatrix(rows, cols, rowPtr, colIdx, signs);
    }

    /// <summary>y = A · x (length Rows).</summary>
    public void Multiply(ReadOnlySpan<double> x, Span<double> y)
    {
        for (int r = 0; r < Rows; r++)
        {
            double sum = 0.0;
            int end = _rowPtr[r + 1];
            for (int k = _rowPtr[r]; k < end; k++)
                sum += _signs[k] * x[_colIndices[k]];
            y[r] = sum;
        }
    }

    /// <summary>y = Aᵀ · x (length Cols).</summary>
    public void MultiplyTranspose(ReadOnlySpan<double> x, Span<double> y)
    {
        y.Slice(0, Cols).Clear();
        for (int r = 0; r < Rows; r++)
        {
            double xr = x[r];
            if (xr == 0.0) continue;
            int end = _rowPtr[r + 1];
            for (int k = _rowPtr[r]; k < end; k++)
                y[_colIndices[k]] += _signs[k] * xr;
        }
    }

    /// <summary>Adds A · Aᵀ (Rows × Rows) into <paramref name="dest"/>.</summary>
    public void GramRows(double[,] dest)
    {
        // Build column-to-row buckets for fast outer products.
        var byCol = new List<(int Row, sbyte Sign)>[Cols];
        for (int r = 0; r < Rows; r++)
        {
            int end = _rowPtr[r + 1];
            for (int k = _rowPtr[r]; k < end; k++)
                (byCol[_colIndices[k]] ??= new List<(int, sbyte)>()).Add((r, _signs[k]));
        }

        for (int c = 0; c < Cols; c++)
        {
            var list = byCol[c];
            if (list is null) continue;
            for (int a = 0; a < list.Count; a++)
            {
                var (ra, sa) = list[a];
                for (int b = 0; b < list.Count; b++)
                {
                    var (rb, sb) = list[b];
                    dest[ra, rb] += sa * sb;
                }
            }
        }
    }

    /// <summary>Adds Aᵀ · A (Cols × Cols) into <paramref name="dest"/>.</summary>
    public void GramColumns(double[,] dest)
    {
        for (int r = 0; r < Rows; r++)
        {
            int start = _rowPtr[r];
            int end = _rowPtr[r + 1];
            for (int a = start; a < end; a++)
            {
                int ca = _colIndices[a];
                sbyte sa = _signs[a];
                for (int b = start; b < end; b++)
                {
                    int cb = _colIndices[b];
                    dest[ca, cb] += sa * _signs[b];
                }
            }
        }
    }

    /// <summary>Computes dest = A · Bᵀ (A.Rows × B.Rows), where A.Cols == B.Cols.</summary>
    public static void MultiplyRowInnerProducts(SparseSignedMatrix a, SparseSignedMatrix b, double[,] dest)
    {
        var bByCol = new List<(int Row, sbyte Sign)>[b.Cols];
        for (int r = 0; r < b.Rows; r++)
        {
            int end = b._rowPtr[r + 1];
            for (int k = b._rowPtr[r]; k < end; k++)
                (bByCol[b._colIndices[k]] ??= new List<(int, sbyte)>()).Add((r, b._signs[k]));
        }

        for (int ra = 0; ra < a.Rows; ra++)
        {
            int end = a._rowPtr[ra + 1];
            for (int k = a._rowPtr[ra]; k < end; k++)
            {
                int col = a._colIndices[k];
                sbyte sa = a._signs[k];
                var bList = bByCol[col];
                if (bList is null) continue;
                for (int t = 0; t < bList.Count; t++)
                {
                    var (rb, sb) = bList[t];
                    dest[ra, rb] += sa * sb;
                }
            }
        }
    }
}
