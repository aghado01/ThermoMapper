// src/maths/linalg/ConjugateGradient.cs
#nullable enable
using System;

namespace Maths.LinAlg;

/// <summary>
/// Matrix-free rectangular linear operator <c>M ∈ ℝ^(Rows × Columns)</c> exposing
/// forward (<c>Mx</c>) and transpose (<c>Mᵀy</c>) actions for normal-equation /
/// least-squares Krylov solvers (<see cref="ConjugateGradient.SolveLeastSquares"/>).
/// </summary>
public interface IRectangularOperator
{
    int Rows { get; }
    int Columns { get; }

    /// <summary>Computes <c>y = M·x</c>. Must not alias <paramref name="x"/> and <paramref name="y"/>.</summary>
    void Apply(ReadOnlySpan<double> x, Span<double> y);

    /// <summary>Computes <c>x = Mᵀ·y</c>. Must not alias <paramref name="y"/> and <paramref name="x"/>.</summary>
    void ApplyTranspose(ReadOnlySpan<double> y, Span<double> x);
}

/// <summary>
/// Matrix-free Preconditioned Conjugate Gradient (PCG) for symmetric positive
/// (semi-)definite systems <c>AX = B</c>, plus Hestenes–Stiefel CGLS for
/// rank-deficient / rectangular least-squares <c>min_x ‖Mx − b‖₂</c>.
/// </summary>
/// <remarks>
/// Mirrors <see cref="LOBPCG"/>'s operator seam: consumes <see cref="ILinearOperator"/>,
/// an optional <see cref="IPreconditioner"/>, and an optional null-space constraint
/// block <c>Y</c> so consistent singular systems (e.g. ungrounded graph Laplacians)
/// converge to the unique solution orthogonal to <c>span(Y)</c>.
/// </remarks>
public static class ConjugateGradient
{
    public sealed record Options
    {
        public int MaxIterations { get; init; } = 500;
        public double Tolerance { get; init; } = 1e-10;
        public IPreconditioner? Preconditioner { get; init; }
        public double[]? Constraints { get; init; }
        public int ConstraintColumns { get; init; }
    }

    public readonly record struct Result(int Iterations, double ResidualNorm, bool Converged);

    /// <summary>
    /// Solves <c>AX = B</c> for a flat column-major right-hand-side block <paramref name="rhs"/>
    /// (length <c>op.Dimension × columns</c>) into <paramref name="solution"/> (zero-initialized
    /// internally unless <paramref name="warmStart"/> is <see langword="true"/>).
    /// </summary>
    public static Result Solve(
        ILinearOperator op,
        ReadOnlySpan<double> rhs,
        Span<double> solution,
        int columns = 1,
        Options? options = null,
        bool warmStart = false)
    {
        ArgumentNullException.ThrowIfNull(op);
        if (columns < 0)
            throw new ArgumentOutOfRangeException(nameof(columns));

        options ??= new Options();
        int n = op.Dimension;
        if (rhs.Length < n * columns)
            throw new ArgumentException("RHS buffer is shorter than Dimension * columns.", nameof(rhs));
        if (solution.Length < n * columns)
            throw new ArgumentException("Solution buffer is shorter than Dimension * columns.", nameof(solution));

        if (n == 0 || columns == 0)
            return new Result(0, 0.0, true);

        int maxIter = Math.Max(1, options.MaxIterations);
        double tol = options.Tolerance;
        IPreconditioner? precond = options.Preconditioner;

        double[]? constraints = null;
        int constraintCols = 0;
        if (options.Constraints is { } rawY && options.ConstraintColumns > 0)
        {
            int req = options.ConstraintColumns;
            var normY = new double[n * req];
            constraintCols = OrthonormalizeColumns(rawY.AsSpan(0, n * req), n, req, normY);
            if (constraintCols > 0)
                constraints = normY;
        }

        if (!warmStart)
            solution.Slice(0, n * columns).Clear();

        var x = new double[n];
        var r = new double[n];
        var z = new double[n];
        var p = new double[n];
        var ap = new double[n];

        int maxItersUsed = 0;
        double worstResidual = 0.0;
        bool allConverged = true;

        for (int col = 0; col < columns; col++)
        {
            int off = col * n;
            ReadOnlySpan<double> bCol = rhs.Slice(off, n);
            Span<double> xOut = solution.Slice(off, n);

            if (warmStart)
                xOut.CopyTo(x);
            else
                Array.Clear(x);

            if (constraints is not null)
                DeflateVector(x, constraints, n, constraintCols);

            double bNorm = Norm2(bCol);
            if (bNorm == 0.0 && !warmStart)
            {
                xOut.Clear();
                continue;
            }

            if (warmStart)
            {
                op.Apply(x, ap, 1);
                for (int i = 0; i < n; i++)
                    r[i] = bCol[i] - ap[i];
            }
            else
            {
                bCol.CopyTo(r);
            }

            if (constraints is not null)
                DeflateVector(r, constraints, n, constraintCols);

            double rNorm = Norm2(r);
            double stopThresh = tol * Math.Max(1.0, bNorm);
            if (rNorm <= stopThresh)
            {
                x.AsSpan().CopyTo(xOut);
                if (rNorm > worstResidual) worstResidual = rNorm;
                continue;
            }

            ApplyPreconditioner(precond, r, z, n);
            if (constraints is not null)
                DeflateVector(z, constraints, n, constraintCols);

            z.AsSpan().CopyTo(p);
            double rz = Dot(r, z);

            int iters = 0;
            bool colConverged = false;
            for (int iter = 0; iter < maxIter; iter++)
            {
                iters = iter + 1;
                op.Apply(p, ap, 1);
                if (constraints is not null)
                    DeflateVector(ap, constraints, n, constraintCols);

                double pAp = Dot(p, ap);
                if (pAp <= 1e-30 * Math.Max(1.0, bNorm * bNorm))
                {
                    // Reached numerical nullspace on a consistent PSD system.
                    rNorm = Norm2(r);
                    colConverged = rNorm <= Math.Max(stopThresh, 1e-7 * Math.Max(1.0, bNorm));
                    break;
                }

                double alpha = rz / pAp;
                for (int i = 0; i < n; i++)
                {
                    x[i] += alpha * p[i];
                    r[i] -= alpha * ap[i];
                }

                if (constraints is not null)
                {
                    DeflateVector(x, constraints, n, constraintCols);
                    DeflateVector(r, constraints, n, constraintCols);
                }

                rNorm = Norm2(r);
                if (rNorm <= stopThresh)
                {
                    colConverged = true;
                    break;
                }

                ApplyPreconditioner(precond, r, z, n);
                if (constraints is not null)
                    DeflateVector(z, constraints, n, constraintCols);

                double rzNew = Dot(r, z);
                if (rz <= 0.0 || rzNew <= 0.0)
                    break;

                double beta = rzNew / rz;
                for (int i = 0; i < n; i++)
                    p[i] = z[i] + beta * p[i];

                rz = rzNew;
            }

            x.AsSpan().CopyTo(xOut);
            if (iters > maxItersUsed) maxItersUsed = iters;
            if (rNorm > worstResidual) worstResidual = rNorm;
            allConverged &= colConverged;
        }

        return new Result(maxItersUsed, worstResidual, allConverged);
    }

    /// <summary>
    /// Hestenes–Stiefel CGLS solver for <c>min_x ‖Mx − b‖₂</c> (minimum-norm least-squares
    /// solution when <c>x</c> starts at zero, including rank-deficient <c>M</c> without
    /// explicitly squaring the condition number into <c>MᵀM</c>). Writes the final residual
    /// <c>r = b − Mx</c> (the orthogonal projection of <c>b</c> onto <c>(im M)⊥</c>) into
    /// <paramref name="residualOut"/> when non-empty.
    /// </summary>
    public static Result SolveLeastSquares(
        IRectangularOperator op,
        ReadOnlySpan<double> rhs,
        Span<double> solution,
        Span<double> residualOut = default,
        int maxIterations = 500,
        double tolerance = 1e-10)
    {
        ArgumentNullException.ThrowIfNull(op);
        int m = op.Rows;
        int n = op.Columns;
        if (rhs.Length < m)
            throw new ArgumentException("RHS length must be at least op.Rows.", nameof(rhs));
        if (solution.Length < n)
            throw new ArgumentException("Solution length must be at least op.Columns.", nameof(solution));
        if (!residualOut.IsEmpty && residualOut.Length < m)
            throw new ArgumentException("Residual buffer length must be at least op.Rows.", nameof(residualOut));

        solution.Slice(0, n).Clear();
        if (m == 0)
            return new Result(0, 0.0, true);

        if (n == 0)
        {
            if (!residualOut.IsEmpty)
                rhs.Slice(0, m).CopyTo(residualOut);
            return new Result(0, 0.0, true);
        }

        var r = new double[m];
        rhs.Slice(0, m).CopyTo(r);

        var s = new double[n];
        op.ApplyTranspose(r, s);
        double gamma = Dot(s, s);
        double s0Norm = Math.Sqrt(gamma);
        double bNorm = Norm2(r);
        double stopThresh = tolerance * Math.Max(1.0, Math.Max(s0Norm, bNorm));

        if (s0Norm <= stopThresh)
        {
            if (!residualOut.IsEmpty)
                r.AsSpan().CopyTo(residualOut);
            return new Result(0, s0Norm, true);
        }

        var p = new double[n];
        s.AsSpan().CopyTo(p);
        var q = new double[m];

        int maxIter = Math.Max(1, maxIterations);
        int iters = 0;
        bool converged = false;
        double sNorm = s0Norm;

        for (int iter = 0; iter < maxIter; iter++)
        {
            iters = iter + 1;
            op.Apply(p, q);
            double qq = Dot(q, q);
            if (qq <= 1e-30 * Math.Max(1.0, gamma))
            {
                converged = sNorm <= Math.Max(stopThresh, 1e-7 * Math.Max(1.0, s0Norm));
                break;
            }

            double alpha = gamma / qq;
            for (int j = 0; j < n; j++)
                solution[j] += alpha * p[j];
            for (int i = 0; i < m; i++)
                r[i] -= alpha * q[i];

            op.ApplyTranspose(r, s);
            double gammaNew = Dot(s, s);
            sNorm = Math.Sqrt(gammaNew);
            if (sNorm <= stopThresh)
            {
                converged = true;
                break;
            }

            double beta = gammaNew / gamma;
            for (int j = 0; j < n; j++)
                p[j] = s[j] + beta * p[j];

            gamma = gammaNew;
        }

        if (!residualOut.IsEmpty)
            r.AsSpan().CopyTo(residualOut);

        return new Result(iters, sNorm, converged);
    }

    private static void ApplyPreconditioner(IPreconditioner? precond, ReadOnlySpan<double> r, Span<double> z, int n)
    {
        if (precond is null)
            r.Slice(0, n).CopyTo(z);
        else
            precond.Apply(r, z, 1);
    }

    private static int OrthonormalizeColumns(ReadOnlySpan<double> src, int n, int cols, Span<double> dst)
    {
        int kept = 0;
        for (int c = 0; c < cols; c++)
        {
            Span<double> target = dst.Slice(kept * n, n);
            src.Slice(c * n, n).CopyTo(target);

            for (int pass = 0; pass < 2; pass++)
            {
                for (int prev = 0; prev < kept; prev++)
                {
                    ReadOnlySpan<double> q = dst.Slice(prev * n, n);
                    double dot = Dot(q, target);
                    for (int i = 0; i < n; i++)
                        target[i] -= dot * q[i];
                }
            }

            double norm = Norm2(target);
            if (norm > 1e-12)
            {
                double inv = 1.0 / norm;
                for (int i = 0; i < n; i++)
                    target[i] *= inv;
                kept++;
            }
        }

        return kept;
    }

    private static void DeflateVector(Span<double> v, double[] basis, int n, int cols)
    {
        for (int pass = 0; pass < 2; pass++)
        {
            for (int c = 0; c < cols; c++)
            {
                ReadOnlySpan<double> q = basis.AsSpan(c * n, n);
                double dot = Dot(q, v);
                for (int i = 0; i < n; i++)
                    v[i] -= dot * q[i];
            }
        }
    }

    private static double Dot(ReadOnlySpan<double> a, ReadOnlySpan<double> b)
    {
        double sum = 0.0;
        for (int i = 0; i < a.Length; i++)
            sum += a[i] * b[i];
        return sum;
    }

    private static double Norm2(ReadOnlySpan<double> a) => Math.Sqrt(Dot(a, a));
}
