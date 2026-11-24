#nullable enable
using System;
using Maths.LinAlg;
using Xunit;

namespace Maths.LinAlg.Tests;

public sealed class ConjugateGradientTests
{
    private sealed class JacobiDiagPreconditioner : IPreconditioner
    {
        private readonly double[] _invDiag;

        public JacobiDiagPreconditioner(double[,] matrix)
        {
            int n = matrix.GetLength(0);
            _invDiag = new double[n];
            for (int i = 0; i < n; i++)
                _invDiag[i] = matrix[i, i] > 1e-12 ? 1.0 / matrix[i, i] : 1.0;
        }

        public void Apply(ReadOnlySpan<double> residualBlock, Span<double> resultBlock, int columns)
        {
            int n = _invDiag.Length;
            for (int c = 0; c < columns; c++)
            {
                int off = c * n;
                for (int i = 0; i < n; i++)
                    resultBlock[off + i] = residualBlock[off + i] * _invDiag[i];
            }
        }
    }

    private sealed class DenseRectangularOperator : IRectangularOperator
    {
        private readonly double[,] _m;

        public DenseRectangularOperator(double[,] m) => _m = m;
        public int Rows => _m.GetLength(0);
        public int Columns => _m.GetLength(1);

        public void Apply(ReadOnlySpan<double> x, Span<double> y)
        {
            int r = Rows, c = Columns;
            for (int i = 0; i < r; i++)
            {
                double sum = 0.0;
                for (int j = 0; j < c; j++)
                    sum += _m[i, j] * x[j];
                y[i] = sum;
            }
        }

        public void ApplyTranspose(ReadOnlySpan<double> y, Span<double> x)
        {
            int r = Rows, c = Columns;
            for (int j = 0; j < c; j++)
            {
                double sum = 0.0;
                for (int i = 0; i < r; i++)
                    sum += _m[i, j] * y[i];
                x[j] = sum;
            }
        }
    }

    [Fact]
    public void Solve_SpdBlockRhs_MatchesKnownSolutionWithPreconditioner()
    {
        const int n = 24;
        var a = new double[n, n];
        for (int i = 0; i < n; i++)
        {
            a[i, i] = 4.0 + (i % 5);
            if (i + 1 < n) { a[i, i + 1] = -1.0; a[i + 1, i] = -1.0; }
            if (i + 3 < n) { a[i, i + 3] = -0.35; a[i + 3, i] = -0.35; }
        }

        const int cols = 3;
        var xTrue = new double[n * cols];
        var rhs = new double[n * cols];
        var rng = new Random(7);
        for (int t = 0; t < xTrue.Length; t++)
            xTrue[t] = rng.NextDouble() * 4.0 - 2.0;

        var op = new DenseSymmetricOperator(a);
        op.Apply(xTrue, rhs, cols);

        var xGot = new double[n * cols];
        var result = ConjugateGradient.Solve(
            op,
            rhs,
            xGot,
            columns: cols,
            options: new ConjugateGradient.Options
            {
                Tolerance = 1e-12,
                MaxIterations = 200,
                Preconditioner = new JacobiDiagPreconditioner(a),
            });

        Assert.True(result.Converged);
        for (int t = 0; t < xTrue.Length; t++)
            Assert.InRange(Math.Abs(xTrue[t] - xGot[t]), 0.0, 1e-9);
    }

    [Fact]
    public void Solve_SingularCycleLaplacianWithNullSpaceConstraint_RecoversPseudoinverseAction()
    {
        const int n = 12;
        var lap = new double[n, n];
        var ones = new double[n];
        for (int i = 0; i < n; i++)
        {
            lap[i, i] = 2.0;
            lap[i, (i + 1) % n] = -1.0;
            lap[(i + 1) % n, i] = -1.0;
            ones[i] = 1.0;
        }

        // Dipole RHS (+1 at node 0, -1 at node 6): mean-zero, so orthogonal to nullspace.
        // Effective resistance across opposite vertices of C_12 is (6 * 6) / 12 = 3.0.
        var rhs = new double[n];
        rhs[0] = 1.0;
        rhs[n / 2] = -1.0;

        var sol = new double[n];
        var op = new DenseSymmetricOperator(lap);
        var res = ConjugateGradient.Solve(
            op,
            rhs,
            sol,
            options: new ConjugateGradient.Options
            {
                Tolerance = 1e-12,
                Constraints = ones,
                ConstraintColumns = 1,
                Preconditioner = new JacobiDiagPreconditioner(lap),
            });

        Assert.True(res.Converged);
        double effectiveResistance = sol[0] - sol[n / 2];
        Assert.Equal(3.0, effectiveResistance, precision: 9);

        double sum = 0.0;
        for (int i = 0; i < n; i++) sum += sol[i];
        Assert.InRange(Math.Abs(sum), 0.0, 1e-10);
    }

    [Fact]
    public void SolveLeastSquares_RankDeficientMatrix_ProjectsResidualOrthogonally()
    {
        // 5x4 matrix of rank 2 (cols 2 and 3 are linear combinations of cols 0 and 1).
        double[,] m =
        {
            { 1.0,  0.0, 1.0,  2.0 },
            { 0.0,  1.0, 1.0, -1.0 },
            { 1.0,  1.0, 2.0,  1.0 },
            { 2.0, -1.0, 1.0,  5.0 },
            { 0.5,  0.5, 1.0,  0.5 },
        };

        double[] b = { 3.0, -2.0, 1.5, 4.0, -1.0 };
        var op = new DenseRectangularOperator(m);
        var x = new double[4];
        var r = new double[5];

        var result = ConjugateGradient.SolveLeastSquares(op, b, x, r, maxIterations: 100, tolerance: 1e-12);
        Assert.True(result.Converged);

        // Residual r = b - M*x must satisfy M^T * r == 0 (orthogonal to column space of M).
        var mtr = new double[4];
        op.ApplyTranspose(r, mtr);
        for (int j = 0; j < 4; j++)
            Assert.InRange(Math.Abs(mtr[j]), 0.0, 1e-10);

        // Verify r == b - M*x directly.
        var mx = new double[5];
        op.Apply(x, mx);
        for (int i = 0; i < 5; i++)
            Assert.InRange(Math.Abs((b[i] - mx[i]) - r[i]), 0.0, 1e-11);
    }
}
