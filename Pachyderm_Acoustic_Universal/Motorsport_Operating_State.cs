//'Pachyderm-Acoustic: Geometrical Acoustics for Rhinoceros (GPL)   
//' 
//'This file is part of Pachyderm-Acoustic. 
//' 
//'Copyright (c) 2008-2026, Open Research in Acoustical Science and Education, Inc. - a 501(c)3 nonprofit 
//'Pachyderm-Acoustic is free software; you can redistribute it and/or modify 
//'it under the terms of the GNU General Public License as published 
//'by the Free Software Foundation; either version 3 of the License, or 
//'(at your option) any later version. 
//'Pachyderm-Acoustic is distributed in the hope that it will be useful, 
//'but WITHOUT ANY WARRANTY; without even the implied warranty of 
//'MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the 
//'GNU General Public License for more details. 
//' 
//'You should have received a copy of the GNU General Public 
//'License along with Pachyderm-Acoustic; if not, write to the Free Software 
//'Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA. 
using System;
using System.Collections.Generic;
using System.Linq;
using Hare.Geometry;
using Pachyderm_Acoustic.Utilities;

namespace Pachyderm_Acoustic
{
    /// <summary>Per-vehicle, unweighted sound power and explicitly timed motorsport events. SI units.</summary>
    public static class Motorsport_Operating_State
    {
        public const string CoastdownPropagation = "Free-field direct sound with the assumed moving-vehicle front/rear bias, spherical spreading and 343 m/s travel time; no screening, reflection, ground, air absorption or Doppler correction.";
        public const string Propagation = "Isotropic free-field direct sound: spherical spreading and 343 m/s travel time only; no screening, reflection, ground, air absorption, directivity or Doppler correction.";
        public sealed class Spectrum
        {
            public string Name { get; private set; }
            public string Provenance { get; private set; }
            private readonly double[] levels;
            public double[] Levels { get { return (double[])levels.Clone(); } }
            public int BandCount { get { return levels.Length; } }
            public Spectrum(string name, string provenance, double[] unweightedLw)
            {
                if (string.IsNullOrWhiteSpace(name) || string.IsNullOrWhiteSpace(provenance)) throw new ArgumentException("A profile name and measurement provenance are required.");
                if (unweightedLw == null || (unweightedLw.Length != 8 && unweightedLw.Length != 24) ||
                    unweightedLw.Any(x => !Finite(x) || !Finite(AcousticalMath.Intensity_SPL(x)) || AcousticalMath.Intensity_SPL(x) <= 0))
                    throw new ArgumentException("Supply 8 octave or 24 third-octave unweighted per-vehicle Lw values in dB re 1 pW.");
                Name = name; Provenance = provenance; levels = (double[])unweightedLw.Clone();
            }
        }
        public static bool Finite(double value) { return !double.IsNaN(value) && !double.IsInfinity(value); }
        public static double TraversalSeconds(double metres, double startMetresPerSecond, double endMetresPerSecond)
        {
            if (!Finite(metres) || metres <= 0 || !Finite(startMetresPerSecond) || !Finite(endMetresPerSecond) || startMetresPerSecond < 0 || endMetresPerSecond < 0 || startMetresPerSecond + endMetresPerSecond <= 0)
                throw new ArgumentException("A moving interval needs positive length and a positive sum of endpoint speeds.");
            return 2 * metres / (startMetresPerSecond + endMetresPerSecond);
        }
        /// <summary>Hourly equivalent line power: vehicle W * passes/s * traversal s / segment m.</summary>
        public static double[] LineLevels(Spectrum spectrum, double passesPerHour, double traversalSeconds, double metres)
        {
            if (spectrum == null || !Finite(passesPerHour) || passesPerHour <= 0 || !Finite(traversalSeconds) || traversalSeconds <= 0 || !Finite(metres) || metres <= 0)
                throw new ArgumentException("Positive finite pass rate, duration and length are required.");
            double factor = passesPerHour / 3600 * traversalSeconds / metres;
            // SPL_Intensity is a display helper with a 0 dB floor; power encoding must remain unclipped.
            return spectrum.Levels.Select(x => 10 * Math.Log10(AcousticalMath.Intensity_SPL(x) * factor / 1E-12)).ToArray();
        }
        /// <summary>Hourly equivalent stationary event power; event rate is per vehicle, not per paired run.</summary>
        public static double[] StationaryLevels(Spectrum spectrum, double eventsPerHour, double seconds)
        {
            return LineLevels(spectrum, eventsPerHour, seconds, 1);
        }
        /// <summary>Speed-dependent corrections to the existing motorsport FHWA baseline for one throttle state.</summary>
        public sealed class FhwaCalibration
        {
            private readonly int vehicle, pavement;
            private readonly bool fullThrottle, thirdOctave, useTnm30;
            private string TnmVersion => useTnm30 ? "3.0" : "1.0";
            private readonly double[] speeds;
            private readonly double[][] corrections;

            public FhwaCalibration(int vehicle, int pavement, bool fullThrottle, bool thirdOctave,
                IEnumerable<KeyValuePair<double, Spectrum>> measurements)
                : this(vehicle, pavement, fullThrottle, thirdOctave, measurements, false)
            {
            }

            public FhwaCalibration(int vehicle, int pavement, bool fullThrottle, bool thirdOctave,
                IEnumerable<KeyValuePair<double, Spectrum>> measurements, bool useTnm30)
            {
                if (vehicle < 0 || vehicle > 4 || pavement < 0 || pavement > 3)
                    throw new ArgumentException("Select a valid FHWA vehicle and pavement.");
                this.vehicle = vehicle;
                this.pavement = pavement;
                this.fullThrottle = fullThrottle;
                this.thirdOctave = thirdOctave;
                this.useTnm30 = useTnm30;
                var anchors = measurements.OrderBy(point => point.Key).GroupBy(point => point.Key).ToArray();
                speeds = anchors.Select(group => group.Key).ToArray();
                corrections = new double[anchors.Length][];
                for (int i = 0; i < anchors.Length; i++)
                {
                    double[] baseline = Baseline(speeds[i]);
                    double[][] measured = anchors[i].Select(point => point.Value.Levels).ToArray();
                    if (measured.Any(levels => levels.Length != baseline.Length))
                        throw new ArgumentException("Calibration spectra must match the selected band resolution.");
                    corrections[i] = baseline.Select((level, band) =>
                        10 * Math.Log10(measured.Average(spectrum => AcousticalMath.Intensity_SPL(spectrum[band])) / 1E-12) - level).ToArray();
                }
            }

            private double[] Baseline(double speedKph)
            {
                if (!Finite(speedKph) || speedKph < 0) throw new ArgumentException("Speed must be finite and nonnegative.");
                // TNM line power has a 1/speed term. One vehicle/hour at s km/h occupies 1/(1000*s) vehicles/m.
                // Use the 1 km/h baseline for sub-1 km/h emission. Actual traversal timing still starts at rest.
                double speed = Math.Max(1, speedKph);
                int[] counts = new int[5];
                counts[vehicle] = 1;
                var line = useTnm30
                    ? StandardConstructions.Vehicle_Noise.FHWA_TNM30_SoundPower(speed, pavement,
                        counts[0], counts[1], counts[2], counts[3], counts[4], fullThrottle)
                    : StandardConstructions.Vehicle_Noise.FHWA_TNM10_SoundPower(speed, pavement,
                        counts[0], counts[1], counts[2], counts[3], counts[4], fullThrottle);
                double occupancyCorrection = 10 * Math.Log10(1000 * speed);
                double[] levels = line.Select(level => level + occupancyCorrection).ToArray();
                if (thirdOctave)
                    levels = AcousticalMath.ConvertBandEnergy(levels.Select(AcousticalMath.Intensity_SPL).ToArray(), true)
                        .Select(watts => 10 * Math.Log10(watts / 1E-12)).ToArray();
                return levels;
            }

            public Spectrum AtSpeed(double speedKph)
            {
                double[] levels = Baseline(speedKph);
                string condition = fullThrottle ? "Full throttle" : "Coast (FHWA non-full-throttle proxy)";
                if (speeds.Length == 0) return new Spectrum(condition, $"Uncalibrated FHWA TNM {TnmVersion} baseline", levels);
                int upper = Array.BinarySearch(speeds, speedKph);
                if (upper < 0) upper = ~upper;
                int lower = Math.Max(0, upper - 1);
                upper = Math.Min(speeds.Length - 1, upper);
                double fraction = upper == lower ? 0 : (speedKph - speeds[lower]) / (speeds[upper] - speeds[lower]);
                for (int band = 0; band < levels.Length; band++)
                    levels[band] += corrections[lower][band] + fraction * (corrections[upper][band] - corrections[lower][band]);
                return new Spectrum(condition, $"FHWA TNM {TnmVersion} with measured band corrections", levels);
            }
        }


        public static Spectrum TraversalAverage(IList<Leg> legs)
        {
            var profile = legs[0].Sound;
            double[] energy = new double[profile.BandCount];
            double seconds = 0;
            foreach (var leg in legs)
            {
                double[] levels = leg.Sound.Levels;
                for (int band = 0; band < energy.Length; band++)
                    energy[band] += AcousticalMath.Intensity_SPL(levels[band]) * leg.DurationSeconds;
                seconds += leg.DurationSeconds;
            }
            return new Spectrum(profile.Name, profile.Provenance,
                energy.Select(joules => 10 * Math.Log10(joules / seconds / 1E-12)).ToArray());
        }


        public sealed class Leg
        {
            public Point Start, End;
            public double StartSeconds, DurationSeconds, StartSpeed, EndSpeed;
            public Spectrum Sound;
            public bool CoastdownDirectivity;
            public Point Position(double localTime)
            {
                double u = Math.Max(0, Math.Min(1, localTime / DurationSeconds));
                double sum = StartSpeed + EndSpeed;
                double fraction = sum > 0 ? (2 * StartSpeed * u + (EndSpeed - StartSpeed) * u * u) / sum : u;
                return new Point(Start.x + (End.x - Start.x) * fraction, Start.y + (End.y - Start.y) * fraction, Start.z + (End.z - Start.z) * fraction);
            }
        }
        public sealed class Pass
        {
            public double StartSeconds;
            public IList<Leg> Legs;
        }
        public sealed class FastResult
        {
            public double LAFmax;
            public double PeakSeconds;
            public double StepSeconds;
        }
        /// <summary>Sum timed received band energies incoherently, then A-weight and Fast-filter (125 ms).
        /// Retarded positions use direct-path travel time. Check time-step convergence near sharp transients.</summary>
        public static FastResult Evaluate(IList<Pass> passes, Point receiver, double stepSeconds = 0.005)
        {
            if (passes == null || passes.Count == 0 || !Finite(stepSeconds) || stepSeconds <= 0 || stepSeconds > .025)
                throw new ArgumentException("Supply timed passes and a time step in (0, 0.025] seconds.");
            if (receiver == null || !Finite(receiver.x) || !Finite(receiver.y) || !Finite(receiver.z))
                throw new ArgumentException("Receiver coordinates must be finite metres.");
            int bands = 0;
            double first = double.PositiveInfinity, last = double.NegativeInfinity;
            foreach (Pass pass in passes)
            {
                if (pass == null || !Finite(pass.StartSeconds) || pass.Legs == null || pass.Legs.Count == 0)
                    throw new ArgumentException("Each pass needs finite timing and trajectory legs.");
                double end = 0;
                Point previousEnd = null;
                foreach (Leg leg in pass.Legs)
                {
                    if (leg == null || leg.Sound == null || !Finite(leg.StartSeconds) || leg.StartSeconds < end - 1e-8 ||
                        !Finite(leg.DurationSeconds) || leg.DurationSeconds <= 0 || !Finite(leg.StartSpeed) ||
                        !Finite(leg.EndSpeed) || leg.StartSpeed < 0 || leg.EndSpeed < 0 || Math.Max(leg.StartSpeed, leg.EndSpeed) >= 343)
                        throw new ArgumentException("Trajectory legs must be ordered, nonoverlapping, positive-duration and subsonic.");
                    if (leg.Start == null || leg.End == null || !Finite(leg.Start.x) || !Finite(leg.Start.y) || !Finite(leg.Start.z) ||
                        !Finite(leg.End.x) || !Finite(leg.End.y) || !Finite(leg.End.z))
                        throw new ArgumentException("Trajectory coordinates must be finite metres.");
                    if (previousEnd != null && Distance(previousEnd, leg.Start) > 1e-8)
                        throw new ArgumentException("A pass trajectory must be continuous; enter separate events as separate passes.");
                    double sumSpeed = leg.StartSpeed + leg.EndSpeed;
                    double chordSpeed = Distance(leg.Start, leg.End) / leg.DurationSeconds *
                        (sumSpeed > 0 ? 2 * Math.Max(leg.StartSpeed, leg.EndSpeed) / sumSpeed : 1);
                    if (!Finite(chordSpeed) || chordSpeed >= 343) throw new ArgumentException("Actual trajectory motion must be subsonic.");
                    previousEnd = leg.End;
                    if (bands == 0) bands = leg.Sound.BandCount;
                    if (bands != leg.Sound.BandCount) throw new ArgumentException("Use one band resolution for a timed evaluation.");
                    end = leg.StartSeconds + leg.DurationSeconds;
                    first = Math.Min(first, pass.StartSeconds + leg.StartSeconds);
                    last = Math.Max(last, pass.StartSeconds + end + Math.Max(Distance(receiver, leg.Start), Distance(receiver, leg.End)) / 343);
                }
            }
            double samples = Math.Ceiling((last - first + 1) / stepSeconds);
            if (!Finite(samples) || samples <= 0 || samples > 10000000 || samples * passes.Count > 100000000)
                throw new ArgumentException("The requested timeline is too large; evaluate a shorter event window or fewer cars.");
            long count = (long)samples;
            double fast = 0, peak = 0, peakTime = first;
            double alpha = Math.Exp(-stepSeconds / .125);
            var powers = new Dictionary<Spectrum, double[]>();
            foreach (Pass pass in passes) foreach (Leg leg in pass.Legs)
                if (!powers.ContainsKey(leg.Sound)) powers.Add(leg.Sound, leg.Sound.Levels.Select(AcousticalMath.Intensity_SPL).ToArray());
            // Reuse native-band A weighting at 1 W, safely above the legacy display floor.
            double[] aFactors = new double[bands];
            for (int band = 0; band < bands; band++)
            {
                double[] unitBand = Enumerable.Repeat(double.NegativeInfinity, bands).ToArray();
                unitBand[band] = 120;
                aFactors[band] = AcousticalMath.Intensity_SPL(AcousticalMath.Sound_Pressure_Level_A(unitBand));
            }
            double[] energy = new double[bands];
            for (long sample = 0; sample < count; sample++)
            {
                double time = first + (sample + .5) * stepSeconds;
                Array.Clear(energy, 0, bands);
                foreach (Pass pass in passes)
                {
                    // Arrival time is monotone for a continuous subsonic trajectory, including explicit gaps.
                    int lo = 0, hi = pass.Legs.Count - 1;
                    while (lo <= hi)
                    {
                        int mid = lo + (hi - lo) / 2;
                        Leg leg = pass.Legs[mid];
                        double arrivalStart = pass.StartSeconds + leg.StartSeconds + Distance(receiver, leg.Start) / 343;
                        double arrivalEnd = pass.StartSeconds + leg.StartSeconds + leg.DurationSeconds + Distance(receiver, leg.End) / 343;
                        if (time < arrivalStart) { hi = mid - 1; continue; }
                        if (time >= arrivalEnd) { lo = mid + 1; continue; }
                        double a = 0, b = leg.DurationSeconds;
                        for (int iteration = 0; iteration < 24; iteration++)
                        {
                            double emit = .5 * (a + b);
                            double arrival = pass.StartSeconds + leg.StartSeconds + emit + Distance(receiver, leg.Position(emit)) / 343;
                            if (arrival < time) a = emit; else b = emit;
                        }
                        Point position = leg.Position(.5 * (a + b));
                        double distance = Distance(receiver, position);
                        if (distance < .001) throw new ArgumentException("A microphone intersects the source trajectory; free-field point-source evaluation is singular.");
                        // Same isotropic spreading convention as Direct_Sound, without its static-scene effects.
                        double spread = 4 * Math.PI * distance * distance;
                        double[] power = powers[leg.Sound];
                        double cosine = leg.CoastdownDirectivity
                            ? Environment.LineSource.Coastdown.HeadingCosine(leg.End - leg.Start, receiver - position)
                            : 0;
                        for (int band = 0; band < bands; band++)
                            energy[band] += power[band] * Environment.LineSource.Coastdown.Gain(band, bands, cosine) / spread;
                        break;
                    }
                }
                double weighted = 0;
                for (int band = 0; band < bands; band++) weighted += energy[band] * aFactors[band];
                fast = alpha * fast + (1 - alpha) * weighted;
                if (fast > peak) { peak = fast; peakTime = first + (sample + 1) * stepSeconds; }
            }
            return new FastResult { LAFmax = 10 * Math.Log10(peak / 1E-12), PeakSeconds = peakTime, StepSeconds = stepSeconds };
        }
        private static double Distance(Point a, Point b)
        {
            double x = a.x - b.x, y = a.y - b.y, z = a.z - b.z;
            return Math.Sqrt(x * x + y * y + z * z);
        }
    }
}

