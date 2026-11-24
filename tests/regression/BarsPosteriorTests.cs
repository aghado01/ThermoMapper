using System;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Serialization;
using Maths.Regression.Spline;
using Maths.Regression.Spline.Bars;
using Xunit;

namespace Maths.Regression.Tests;

public class BarsPosteriorTests
{
    [Fact]
    public void JointDrawsRoundTripAndEvaluateTheSameSplineAtNewCoordinates()
    {
        var spec = new BarsFitSpec { Chains = 2, BurnIn = 12, MaxSamples = 17, MasterSeed = 183 };
        double[] x = Enumerable.Range(0, 25).Select(i => i / 24d).ToArray();
        var result = Bars.Run(spec.Resolve(), x, x.Select(t => Math.Sin(8 * t)).ToArray(), x);
        double[] mesh = [0.029, 0.3281, 0.7125];
        var basis = new SplineBasis(spec.Degree);
        var options = new JsonSerializerOptions { NumberHandling = JsonNumberHandling.AllowNamedFloatingPointLiterals };
        foreach (var stored in BarsPosteriorDraw.Ordered(result))
        {
            var live = result.Draws[stored.Chain][stored.Index];
            var reopened = JsonSerializer.Deserialize<BarsPosteriorDraw>(JsonSerializer.Serialize(stored, options), options)!;
            Assert.Equal(mesh.Select(t => basis.Evaluate(live.Knots, live.Coefficients, t)), reopened.Evaluate(basis, mesh));
            Assert.Equal(live.Peak.Spans.ToArray(), reopened.Draw.Peak.Spans.ToArray());
        }
    }
}
