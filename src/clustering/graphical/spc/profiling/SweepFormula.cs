using System;
using System.Collections.Generic;
using System.Linq;
using System.Text.RegularExpressions;

namespace Clustering.Graphical.SPC.Profiling;

internal readonly record struct SweepMoments(double MagnetizationVariance, double EnergyVariance, double FkSusceptibility, double FkReduced);

/// <summary>A product or quotient of named Potts observables and the known scales T and N.</summary>
internal sealed class SweepFormula
{
    private enum Moment { MagnetizationVariance, EnergyVariance, FkSusceptibility, FkReduced }
    private readonly List<(Moment Moment, bool Divide)> _moments = [];
    private int _sitesPower;
    private int _temperaturePower;
    public string Definition { get; }

    public SweepFormula(string expression)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(expression);
        string[] tokens = Regex.Split(expression, "([*/])");
        var terms = new List<string>();
        for (int i = 0; i < tokens.Length; i += 2)
        {
            bool divide = i > 0 && tokens[i - 1] == "/";
            int power = divide ? -1 : 1;
            string symbol = tokens[i].Trim();
            switch (symbol)
            {
                case "chi_m":
                    AddMoment(Moment.MagnetizationVariance, "Var(m)", divide);
                    _sitesPower += power;
                    _temperaturePower -= power;
                    break;
                case "C_v":
                    AddMoment(Moment.EnergyVariance, "Var(E)", divide);
                    _temperaturePower -= 2 * power;
                    break;
                case "chi_fk":
                    AddMoment(Moment.FkSusceptibility, "(mean(sum(FK_size²)) / N)", divide);
                    break;
                case "chi_fk_reduced":
                    AddMoment(Moment.FkReduced, "(mean(sum(non_giant_FK_size²)) / N)", divide);
                    break;
                case "T": _temperaturePower += power; break;
                case "N": _sitesPower += power; break;
                default: throw new FormatException($"Unexpected symbol '{symbol}' in '{expression}'. Use chi_m, C_v, chi_fk, chi_fk_reduced, T or N with * and /.");
            }
        }
        AddScale("N", _sitesPower);
        AddScale("T", _temperaturePower);
        Definition = string.Concat(terms.DefaultIfEmpty("1"));

        void AddMoment(Moment moment, string name, bool divide)
        {
            _moments.Add((moment, divide));
            AddTerm(name, divide);
        }
        void AddScale(string symbol, int power)
        {
            if (power != 0) AddTerm(Math.Abs(power) == 1 ? symbol : $"{symbol}^{Math.Abs(power)}", power < 0);
        }
        void AddTerm(string term, bool divide)
        {
            if (terms.Count == 0 && divide) terms.Add("1");
            if (terms.Count > 0) terms.Add(divide ? " / " : " * ");
            terms.Add(term);
        }
    }

    public double Evaluate(SweepMoments moments, double temperature, int sites)
    {
        double result = 1.0;
        foreach (var (moment, divide) in _moments)
        {
            double value = moment switch
            {
                Moment.MagnetizationVariance => moments.MagnetizationVariance,
                Moment.EnergyVariance => moments.EnergyVariance,
                Moment.FkSusceptibility => moments.FkSusceptibility,
                Moment.FkReduced => moments.FkReduced,
                _ => throw new InvalidOperationException()
            };
            result = divide ? result / value : result * value;
        }
        return Scale(Scale(result, sites, _sitesPower), temperature, _temperaturePower);
    }

    private static double Scale(double value, double scale, int power)
    {
        // Scale the measured value directly so that T² itself need not fit in a double.
        for (int i = 0; i < power; i++) value *= scale;
        for (int i = 0; i > power; i--) value /= scale;
        return value;
    }
}
