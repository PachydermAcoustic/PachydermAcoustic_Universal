// Pachyderm Acoustic - GPL version 3 or later.
// Copyright (c) 2026, Open Research in Acoustical Science and Education, Inc.
using System;
using System.Collections.Generic;
using System.Numerics;
using System.Text;
using System.Globalization;
using System.Threading;
using System.Threading.Tasks;
using Hare.Geometry;
using MathNet.Numerics.LinearAlgebra;
using BEM = Pachyderm_Acoustic.Simulation.BoundaryElementSimulation_FreqDom;

namespace Pachyderm_Acoustic.Source_Constructions
{
    /// <summary>
    /// Experimental exterior, constant-panel Neumann BEM using the existing
    /// frequency-domain BEM kernels. exp(i omega t), outward normals into air,
    /// coordinates in meters. Finite diaphragms are part of a closed boundary.
    /// Prescribed motion excludes driver mechanics and interior cabinet acoustics.
    /// </summary>
    public sealed class Loudspeaker_Boundary_Radiation
    {
        public const double SoundSpeed = 343;
        public sealed class Panel
        {
            internal readonly BEM.BoundaryElement Element;
            public readonly Point A, B, C, Center;
            public readonly Hare.Geometry.Vector Normal;
            public readonly double MaximumEdge, Area;
            public Panel(Point a, Point b, Point c)
            {
                A = Copy(a); B = Copy(b); C = Copy(c);
                Center = new Point((A.x + B.x + C.x) / 3, (A.y + B.y + C.y) / 3, (A.z + B.z + C.z) / 3);
                Hare.Geometry.Vector ab = B - A, ac = C - A;
                Normal = Hare_math.Cross(ab, ac);
                double length = Normal.Length();
                if (!(length > 1e-16) || !Finite(length)) throw new ArgumentException("Degenerate boundary triangle.");
                Area = length * 0.5; Normal /= length;
                MaximumEdge = Math.Max(ab.Length(), Math.Max(ac.Length(), (C - B).Length()));
                Element = new BEM.BoundaryElement(new[] { A, B, C }, Complex.Zero, Normal, 0);
            }
        }
        private readonly Panel[] panels;
        public Loudspeaker_Boundary_Radiation(IEnumerable<Panel> boundary)
        {
            if (boundary == null) throw new ArgumentNullException(nameof(boundary));
            panels = new List<Panel>(boundary).ToArray();
            if (panels.Length < 4)
                throw new ArgumentException("A closed boundary needs at least four triangles.");
            foreach (Panel panel in panels) if (panel == null) throw new ArgumentException("Null boundary panel.");
        }
        private static Point Copy(Point p)
        {
            if (p == null || !Finite(p.x) || !Finite(p.y) || !Finite(p.z)) throw new ArgumentException("Boundary coordinates must be finite.");
            return new Point(p.x, p.y, p.z);
        }
        private static bool Finite(double x) => !double.IsNaN(x) && !double.IsInfinity(x);
        private static bool Finite(Complex x) => Finite(x.Real) && Finite(x.Imaginary);

        public static double EstimateDenseWorkingBytes(int panelCount)
        {
            // Complex matrix and LU copy, with a third matrix worth of headroom.
            return 48.0 * panelCount * panelCount;
        }

        /// <summary>
        /// Prescribed outward normal pressure derivative, constant on each triangle.
        /// A common scale cancels in the normalized balloon. Relative complex values
        /// retain diaphragm velocity gain, polarity, delay and coherent interference.
        /// The exterior trace is (1/2 I - D)p = -Sg, with no incident field.
        /// </summary>
        public Field Solve(double frequency, Complex[] normalDerivative)
            => Solve(frequency, normalDerivative, CancellationToken.None, null);

        public Field Solve(double frequency, Complex[] normalDerivative,
            CancellationToken cancellation, Action<string, int, int> progress)
        {
            if (!(frequency > 0) || !Finite(frequency)) throw new ArgumentOutOfRangeException(nameof(frequency));
            if (normalDerivative == null || normalDerivative.Length != panels.Length) throw new ArgumentException("One boundary value per triangle is required.");
            double k = 2 * Math.PI * frequency / SoundSpeed;
            foreach (Panel panel in panels)
                if (panel.MaximumEdge > SoundSpeed / (6 * frequency) * 1.001)
                    throw new ArgumentException("Boundary mesh needs at least six samples per wavelength at " + frequency + " Hz.");
            Complex[] derivative = (Complex[])normalDerivative.Clone();
            double excitation = 0;
            foreach (Complex g in derivative)
            {
                if (!Finite(g)) throw new ArgumentException("Boundary excitation must be finite.");
                excitation += g.Magnitude * g.Magnitude;
            }
            if (!(excitation > 0)) throw new ArgumentException("No active diaphragm at " + frequency + " Hz.");
            cancellation.ThrowIfCancellationRequested();
            if ((long)panels.Length * panels.Length > 0x7FEFFFFF)
                throw new InvalidOperationException("The dense matrix exceeds the runtime's single-array limit.");
            var options = new ParallelOptions { CancellationToken = cancellation };
            int completed = 0;
            progress?.Invoke("Assembling boundary matrix", 0, panels.Length);
            var matrix = Matrix<Complex>.Build.Dense(panels.Length, panels.Length);
            var rhs = MathNet.Numerics.LinearAlgebra.Vector<Complex>.Build.Dense(panels.Length);
            Parallel.For(0, panels.Length, options, i =>
            {
                Complex value = Complex.Zero;
                for (int j = 0; j < panels.Length; j++)
                {
                    var integral = BEM.IntegrateElement(panels[i].Center, panels[j].Element, k, i == j);
                    matrix[i, j] = (i == j ? 0.5 : 0) - integral.D;
                    value -= integral.G * derivative[j];
                }
                rhs[i] = value;
                progress?.Invoke("Assembling boundary matrix", Interlocked.Increment(ref completed), panels.Length);
            });
            cancellation.ThrowIfCancellationRequested();
            progress?.Invoke("Factoring matrix (Escape stops after factorization)", 0, 0);
            var pressure = matrix.LU().Solve(rhs);
            cancellation.ThrowIfCancellationRequested();
            foreach (Complex p in pressure) if (!Finite(p)) throw new InvalidOperationException("Nonfinite boundary pressure.");
            double algebraicResidual = (matrix * pressure - rhs).L2Norm() / Math.Max(rhs.L2Norm(), 1e-30);
            if (!(algebraicResidual < 1e-8)) throw new InvalidOperationException("Boundary solve failed its algebraic residual check.");

            // Independent pressure-trace consistency checks between collocation points.
            // This is a discretization diagnostic, not a claim of measured accuracy.
            double[] errors = new double[panels.Length], norms = new double[panels.Length];
            completed = 0;
            progress?.Invoke("Checking boundary trace", 0, panels.Length);
            Parallel.For(0, panels.Length, options, i =>
            {
                Panel panel = panels[i];
                foreach (Point vertex in new[] { panel.A, panel.B, panel.C })
                {
                    Point probe = new Point(0.6 * panel.Center.x + 0.4 * vertex.x, 0.6 * panel.Center.y + 0.4 * vertex.y, 0.6 * panel.Center.z + 0.4 * vertex.z);
                    Complex residual = 0.5 * pressure[i];
                    for (int j = 0; j < panels.Length; j++)
                    {
                        var integral = BEM.IntegrateElement(probe, panels[j].Element, k, i == j);
                        residual += integral.G * derivative[j] - integral.D * pressure[j];
                    }
                    errors[i] += panel.Area * residual.Magnitude * residual.Magnitude;
                    norms[i] += panel.Area * pressure[i].Magnitude * pressure[i].Magnitude;
                }
                progress?.Invoke("Checking boundary trace", Interlocked.Increment(ref completed), panels.Length);
            });
            double error = 0, norm = 0;
            for (int i = 0; i < panels.Length; i++) { error += errors[i]; norm += norms[i]; }
            double boundaryResidual = Math.Sqrt(error / Math.Max(norm, 1e-60));
            if (!(boundaryResidual <= 0.35))
                throw new InvalidOperationException("Independent boundary trace residual is " + boundaryResidual.ToString("P1", CultureInfo.InvariantCulture) + "; refine the mesh (limit 35%).");
            return new Field(panels, pressure.ToArray(), derivative, k, algebraicResidual, boundaryResidual);
        }
        public sealed class Field
        {
            private readonly Panel[] panels;
            private readonly Complex[] pressure, derivative;
            private readonly Point[][] samples;
            private readonly double k;
            public double AlgebraicResidual { get; }
            public double BoundaryResidual { get; }
            internal Field(Panel[] panels, Complex[] pressure, Complex[] derivative, double k, double algebraic, double boundary)
            {
                this.panels = panels; this.pressure = pressure; this.derivative = derivative; this.k = k;
                AlgebraicResidual = algebraic; BoundaryResidual = boundary;
                samples = Array.ConvertAll(panels, panel => Array.ConvertAll(new[] { panel.A, panel.B, panel.C }, vertex =>
                    new Point((panel.Center.x + vertex.x) / 2, (panel.Center.y + vertex.y) / 2, (panel.Center.z + vertex.z) / 2)));
            }
            /// <summary>Far-field coefficient of Dp-Sg: p(r d) ~ exp(-ikr) F(d) / r.</summary>
            public Complex FarField(Hare.Geometry.Vector direction)
            {
                double length = direction.Length();
                if (!(length > 0) || !Finite(length)) throw new ArgumentException("A finite nonzero direction is required.");
                direction = direction / length;
                Complex result = Complex.Zero;
                for (int j = 0; j < panels.Length; j++)
                {
                    Panel panel = panels[j];
                    Complex factor = Complex.ImaginaryOne * k * Hare_math.Dot(direction, panel.Normal) * pressure[j] - derivative[j];
                    // Degree-two triangle quadrature for the smooth far-field phase.
                    foreach (Point point in samples[j])
                    {
                        double phase = k * (direction.dx * point.x + direction.dy * point.y + direction.dz * point.z);
                        result += factor * Complex.FromPolarCoordinates(panel.Area / (12 * Math.PI), phase);
                    }
                }
                if (!Finite(result)) throw new InvalidOperationException("Nonfinite far field.");
                return result;
            }
            public string Balloon() => Balloon(CancellationToken.None, null);

            public string Balloon(CancellationToken cancellation, Action<string, int, int> progress)
            {
                double[,] magnitude = new double[72, 37];
                double maximum = 0;
                progress?.Invoke("Sampling far field", 0, 72);
                for (int v = 0; v < 72; v++)
                {
                    cancellation.ThrowIfCancellationRequested();
                    double phi = 2 * Math.PI * v / 72 + Math.PI / 2;
                    for (int u = 0; u < 37; u++)
                    {
                        double theta = Math.PI * u / 36;
                        double value = FarField(new Hare.Geometry.Vector(Math.Sin(theta) * Math.Cos(phi), Math.Cos(theta), Math.Sin(theta) * Math.Sin(phi))).Magnitude;
                        magnitude[v, u] = value; maximum = Math.Max(maximum, value);
                    }
                    progress?.Invoke("Sampling far field", v + 1, 72);
                }
                if (!(maximum > 1e-20)) throw new InvalidOperationException("All driver fields cancel at this frequency.");
                var code = new StringBuilder();
                for (int v = 0; v < 72; v++)
                {
                    for (int u = 0; u < 37; u++)
                    {
                        if (u > 0) code.Append(' ');
                        double attenuation = -20 * Math.Log10(Math.Max(0.001, magnitude[v, u] / maximum));
                        code.Append(Math.Max(0, Math.Min(60, attenuation)).ToString("0.000", CultureInfo.InvariantCulture));
                    }
                    code.Append(';');
                }
                return code.ToString();
            }
        }
    }
}

