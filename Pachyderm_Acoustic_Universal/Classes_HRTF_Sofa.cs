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

using PureHDF;
using System;
using System.Linq;
using System.Collections.Generic;
using System.IO;
using Hare.Geometry;
using Vector = Hare.Geometry.Vector;
using Pachyderm_Acoustic.Utilities;
using Pachyderm_Acoustic.Audio;

namespace Pachyderm_Acoustic
{
    namespace Audio
    {
        public class HRTF
        {
            public Topology T;
            public Voxel_Grid VG;
            Hare.Geometry.Point[][] P;
            int Fnum = 0;
            List<int>[] bins;
            List<Vector> emitterVectors;
            double[,] emitterdirs;
            float[][][] HRIR;
            int[] Face_Centroid_ID;
            Point origin;
            Random rand = new Random();
            private int Fs;
            Vector[] PrincipalDirections;
            double[] Azi, Alt;

            public bool AngularDistancePass { get; private set; }
            public bool GlobeCoveragePass { get; private set; }
            public string ValidationMessage { get; private set; }
            public bool ValidationPassed => AngularDistancePass && GlobeCoveragePass;

            public double AvgAngularDistanceFrontal { get; private set; }
            public double AvgAngularDistanceRear { get; private set; }
            public double MaxCoverageGap { get; private set; }

            double[][][] Loaded_HRIR;
            double[][][] Loaded_HRIR_44100;
            double[][] Translation;

            public HRTF(string SofafilePath)
            {
                using (var file = H5File.OpenRead(SofafilePath))
                {
                    if (file.AttributeExists("Conventions") &&
                        !file.Attribute("Conventions").Read<string>().Contains("SOFA", StringComparison.OrdinalIgnoreCase))
                        throw new InvalidDataException("Expected a SOFA file containing head-related impulse responses.");

                    emitterdirs = ReadSourcePosition(file);
                    Fs = ReadSamplingFrequency(file);
                    HRIR = ReadImpulseResponses(file, emitterdirs.GetLength(0));

                    // Tolerances for dataset validation should be treated with a pinch of salt - they are somewhat arbitrary but based on experience with a range of datasets

                    AngularDistancePass = CheckHrtfAngularDistance();
                    GlobeCoveragePass = CheckHrtfGlobeCoverage(15.0);

                    if (!AngularDistancePass && !GlobeCoveragePass)
                    {
                        ValidationMessage = "HRTF failed both angular distance and globe coverage checks:\n" +
                                            $"Average angular distance in front hemisphere: {AvgAngularDistanceFrontal:F2}° (tolerance: 8°)\n" +
                                            $"Average angular distance in back hemisphere: {AvgAngularDistanceRear:F2}°";

                        if (AvgAngularDistanceRear >= 150)
                        {
                            ValidationMessage += " (Warning: rear hemisphere appears to be effectively empty)";
                        }

                        ValidationMessage += $"\nMaximum coverage gap found: {MaxCoverageGap:F2}° (tolerance: 15°)\n" +
                                             "For more detailed diagnostics and a visualisation of the sampling density of your .SOFA file, please see: \n" +
                                             "https://github.com/domfrbassett/HRTF_Diagnostic_Tool";
                    }
                    else if (!AngularDistancePass)
                    {
                        ValidationMessage = "HRTF failed angular distance check.\n" +
                                            $"Average angular distance in front hemisphere: {AvgAngularDistanceFrontal:F2}° (tolerance: 8°)\n" +
                                            $"Average angular distance in back hemisphere: {AvgAngularDistanceRear:F2}°";

                        if (AvgAngularDistanceRear >= 150)
                        {
                            ValidationMessage += " (Warning: rear hemisphere appears to be effectively empty)";
                        }

                        ValidationMessage += " (tolerance: 8°)\n" +
                                             "For more detailed diagnostics and a visualisation of the sampling density of your .SOFA file, please see:\n" +
                                             "https://github.com/domfrbassett/HRTF_Diagnostic_Tool";
                    }
                    else if (!GlobeCoveragePass)
                    {
                        ValidationMessage = "HRTF failed globe coverage check.\n" +
                                            $"Maximum coverage gap found: {MaxCoverageGap:F2}° (tolerance: 15°)\n" +
                                            "For more detailed diagnostics and a visualisation of the sampling density of your .SOFA file, please see: \n" +
                                            "https://github.com/domfrbassett/HRTF_Diagnostic_Tool";
                    }

                    int order = GetRequiredSubdivisionOrder(emitterdirs.GetLength(0));

                    //Create a reference sphere...
                    VG = Pachyderm_Acoustic.Utilities.Geometry.GeoSphere(order);
                    T = VG.Model[0];
                    PrincipalDirections = new Vector[T.Polygon_Count];
                    for (int i = 0; i < T.Polygon_Count; i++)
                    {
                        Vector d = new Vector(T.Polys[i].Centroid.x, T.Polys[i].Centroid.y, T.Polys[i].Centroid.z);
                        d.Normalize();
                        PrincipalDirections[i] = d;
                    }

                    emitterVectors = new List<Vector>();
                    Alt = new double[T.Polygon_Count];
                    Azi = new double[T.Polygon_Count];
                    bins = new List<int>[T.Polygon_Count];
                    for (int i = 0; i < T.Polygon_Count; i++) bins[i] = new List<int>();

                    Face_Centroid_ID = new int[T.Polygon_Count];
                    for (int i = 0; i < T.Polygon_Count; i++) Face_Centroid_ID[i] = -1;
                    double[] mindist = new double[T.Polygon_Count];
                    for (int i = 0; i < T.Polygon_Count; i++) mindist[i] = double.MaxValue;

                    origin = new Point(0, 0, 0);
                    for (int i = 0; i < emitterdirs.GetLength(0); i++)
                    {
                        double azRad = Math.PI * emitterdirs[i, 0] / 180.0;
                        double elRad = Math.PI * emitterdirs[i, 1] / 180.0;
                        double x = Math.Cos(elRad) * Math.Cos(azRad);
                        double y = Math.Cos(elRad) * Math.Sin(azRad);
                        double z = Math.Sin(elRad);
                        Vector d = new Vector(x, y, z);
                        d.Normalize();
                        emitterVectors.Add(d);
                        X_Event X;
                        VG.Shoot(new Ray(origin, d, 0, rand.Next()), 0, out X);
                        if (X.Hit)
                        {
                            bins[X.Poly_id].Add(i);
                            double l = (T.Polygon_Centroid(X.Poly_id) - X.X_Point).Length();
                            if (l < mindist[X.Poly_id])
                            {
                                Azi[X.Poly_id] = emitterdirs[i, 0];
                                Alt[X.Poly_id] = emitterdirs[i, 1];
                                mindist[X.Poly_id] = l;
                                Face_Centroid_ID[X.Poly_id] = i;
                            }
                        }
                    }

                    var validHRIRs = new List<double[][]>();
                    var validTranslations = new List<double[]>();
                    var validDirections = new List<Vector>();

                    int validFaces = Face_Centroid_ID.Count(id => id != -1);
                    double power = (validFaces / 2.0 - 1) / 2.0;

                    for (int i = 0; i < Directions.Length; i++)
                    {
                        if (Face_Centroid_ID[i] == -1) continue;
                        var hrir = Pach_SP_HRTF.ResampleHRIRWDL(HRIR[Face_Centroid_ID[i]], Fs, 44100);

                        var trans = new double[3];
                        trans[0] = Math.Pow(Math.Abs(Directions[i].dx), power);
                        trans[1] = Math.Pow(Math.Abs(Directions[i].dy), power);
                        trans[2] = Math.Pow(Math.Abs(Directions[i].dz), power);

                        validHRIRs.Add(hrir);
                        validTranslations.Add(trans);
                        validDirections.Add(Directions[i]);
                    }

                    Loaded_HRIR_44100 = validHRIRs.ToArray(); // Store HRIRs resampled to 44100 Hz - useful for many applications and can be retrieved quickly
                    Translation = validTranslations.ToArray();
                    Directions = validDirections.ToArray();
                }
            }

            /// <summary>
            /// This method determines the required subdivision order based on the total number of sources. This assumes a fully covered sphere, which is rarely the case with real HRTF datasets. 
            /// However, it provides a reasonable estimate for the subdivision order needed to achieve a certain number of directions. In the future, this could be improved by analysing the actual distribution of sources in the dataset.
            /// 
            /// </summary>
            /// <param name="totalSources"></param>
            /// <returns></returns>
            public static int GetRequiredSubdivisionOrder(int totalSources)
            {
                if (totalSources <= 20) return 0;    // Order 0: 20 faces
                if (totalSources <= 80) return 1;    // Order 1: 80 faces
                if (totalSources <= 320) return 2;   // Order 2: 320 faces
                if (totalSources <= 1280) return 3;  // Order 3: 1280 faces
                return 4;                            // Order 4: 5120 faces
            }

            public int SampleCt
            {
                get
                {
                    return HRIR[0][0].Length;
                }
            }

            public int DirsCT
            {
                get
                {
                    return T.Polys.Count;
                }
            }

            public Vector[] Directions
            {
                get { return PrincipalDirections; }
                set { PrincipalDirections = value; }
            }

            private bool CheckHrtfAngularDistance()
            {
                int nSources = emitterdirs.GetLength(0);

                // Convert spherical to cartesian unit vectors
                var vectors = new Vector[nSources];
                for (int i = 0; i < nSources; i++)
                {
                    vectors[i] = PachTools.SphericalToCartesian(emitterdirs[i, 0], emitterdirs[i, 1]);
                }

                // Separate front/back using X coordinate (positive = front, negative = back)
                var frontVectors = vectors.Where(v => v.dx >= 0).ToArray();
                var backVectors = vectors.Where(v => v.dx < 0).ToArray();

                // Fail if either hemisphere has no sources
                if (frontVectors.Length == 0 || backVectors.Length == 0)
                    return false;

                // Compute average minimum angular distance
                AvgAngularDistanceFrontal = AverageMinAngularDistance(frontVectors);
                AvgAngularDistanceRear = AverageMinAngularDistance(backVectors);

                // Check against threshold (8°)
                return AvgAngularDistanceFrontal <= 8 && AvgAngularDistanceRear <= 8;
            }

            private bool CheckHrtfGlobeCoverage(double maxAllowedGapDeg)
            {
                var emitters = Enumerable.Range(0, emitterdirs.GetLength(0))
                    .Select(i => PachTools.SphericalToCartesian(emitterdirs[i, 0], emitterdirs[i, 1]))
                    .ToArray();

                int N_az = 73; // Number of azimuthal divisions - approximately 5° spacing
                int N_el = 19; // Number of elevation divisions - approximately 5° spacing

                var refPoints = new List<Hare.Geometry.Vector>();

                for (int elIdx = 0; elIdx < N_el; elIdx++)
                {
                    double el = 90.0 * elIdx / (N_el - 1);
                    for (int azIdx = 0; azIdx < N_az; azIdx++)
                    {
                        double az = 360.0 * azIdx / N_az;
                        refPoints.Add(PachTools.SphericalToCartesian(az, el));
                    }
                }

                MaxCoverageGap = 0.0;
                for (int i = 0; i < refPoints.Count; i++)
                {
                    double minAngle = emitters.Min(emitter => AngularDistanceDegrees(refPoints[i], emitter));
                    if (minAngle > MaxCoverageGap) MaxCoverageGap = minAngle;

                    if (minAngle > maxAllowedGapDeg)
                    {
                        return false;
                    }
                }

                return true;
            }

            public static double AngularDistanceDegrees(Hare.Geometry.Vector v1, Hare.Geometry.Vector v2)
            {
                double dot = Hare.Geometry.Hare_math.Dot(v1, v2);
                dot = Math.Min(1.0, Math.Max(-1.0, dot)); // Clamp to [-1, 1] to avoid NaN
                return Math.Acos(dot) * 180.0 / Math.PI; // Convert radians to degrees
            }

            private double AverageMinAngularDistance(Hare.Geometry.Vector[] vectors)
            {
                int n = vectors.Length;
                double[] minAngles = new double[n];

                for (int i = 0; i < n; i++)
                {
                    double minAngle = 180.0;
                    for (int j = 0; j < n; j++)
                    {
                        if (i == j) continue;
                        double angle = AngularDistanceDegrees(vectors[i], vectors[j]);
                        if (angle < minAngle) minAngle = angle;
                    }
                    minAngles[i] = minAngle;
                }

                return minAngles.Average();
            }

            public double GetAvgAngularDistanceFrontal()
            {
                return AvgAngularDistanceFrontal;
            }

            public double GetAvgAngularDistanceRear()
            {
                return AvgAngularDistanceRear;
            }

            public double GetMaxCoverageGap()
            {
                return MaxCoverageGap;
            }

            /// <summary>Original sampling frequency of the loaded SOFA measurements in Hz.</summary>
            public int SamplingFrequency => Fs;

            private static IH5Dataset RequiredDataset(IH5Group file, string name)
            {
                if (!file.LinkExists(name))
                    throw new InvalidDataException($"The SOFA file is missing {name}.");
                return file.Dataset(name);
            }

            private static int ReadSamplingFrequency(IH5Group file)
            {
                var data = RequiredDataset(file, "Data.SamplingRate");
                if (data.Space.Dimensions.Any(size => size != 1))
                    throw new InvalidDataException("Expected one SOFA sampling frequency.");

                double rate = data.Type.Class == H5DataTypeClass.FixedPoint && data.Type.Size == 4
                    ? (data.Type.FixedPoint.IsSigned ? (double)data.Read<int>() : data.Read<uint>())
                    : ReadNumbers(data).Single();
                if (!double.IsFinite(rate) || rate < 1 || rate > int.MaxValue)
                    throw new InvalidDataException("Invalid SOFA sampling frequency.");
                return (int)Math.Round(rate);
            }

            // PureHDF needs the on-disk precision. Convert only after decoding the dataset.
            private static double[] ReadNumbers(IH5Dataset data)
            {
                return (data.Type.Class, data.Type.Size) switch
                {
                    (H5DataTypeClass.FloatingPoint, 8) => data.Read<double[]>(),
                    (H5DataTypeClass.FloatingPoint, 4) => Array.ConvertAll(data.Read<float[]>(), x => (double)x),
                    _ => throw new InvalidDataException($"Expected 32- or 64-bit floating-point values in {data.Name}.")
                };
            }

            private static double[,] ReadSourcePosition(IH5Group file)
            {
                string name = file.LinkExists("SourcePosition") ? "SourcePosition" : "EmitterPosition";
                if (!file.LinkExists(name))
                    throw new InvalidDataException("The SOFA file is missing SourcePosition and EmitterPosition.");
                var data = file.Dataset(name);
                var dims = data.Space.Dimensions;
                if (dims.Length != 2 || (dims[1] != 3 && dims[0] != 3) || dims.Contains(0UL))
                    throw new InvalidDataException($"Expected an N x 3 or 3 x N array in {data.Name}.");

                bool transposed = dims[1] != 3;
                int count = checked((int)dims[transposed ? 1 : 0]);
                var values = ReadNumbers(data);
                var angles = new double[count, 2];
                for (int i = 0; i < count; i++)
                {
                    angles[i, 0] = values[transposed ? i : i * 3];
                    angles[i, 1] = values[transposed ? count + i : i * 3 + 1];
                    if (!double.IsFinite(angles[i, 0]) || !double.IsFinite(angles[i, 1]))
                        throw new InvalidDataException($"Invalid source angles at measurement {i}.");
                }
                return angles;
            }

            private static float[][][] ReadImpulseResponses(IH5Group file, int measurements)
            {
                var data = RequiredDataset(file, "Data.IR");
                var dims = data.Space.Dimensions;
                if (dims.Length != 3 || dims[0] != (ulong)measurements || dims[1] != 2 || dims[2] == 0)
                    throw new InvalidDataException("Data.IR must contain two ear responses per source position.");

                int length = checked((int)dims[2]);
                var samples = data.Type.Class == H5DataTypeClass.FloatingPoint && data.Type.Size == 4
                    ? data.Read<float[]>()
                    : Array.ConvertAll(ReadNumbers(data), value => (float)value);
                if (Array.Exists(samples, value => !float.IsFinite(value)))
                    throw new InvalidDataException("Data.IR contains a non-finite or out-of-range sample.");

                var responses = new float[measurements][][];
                for (int i = 0; i < measurements; i++)
                {
                    int offset = i * 2 * length;
                    responses[i] = new[]
                    {
                        samples[offset..(offset + length)],
                        samples[(offset + length)..(offset + 2 * length)]
                    };
                }
                return responses;
            }

            double[][] Loaded_Filter;

            public void Load(Direct_Sound Direct, ImageSourceData ISData, Pachyderm_Acoustic.Environment.Receiver_Bank RTData, SystemResponseCompensation.SystemCompensationSettings sysCompSettings, double CO_Time_ms, int targetFs, int Rec_ID, bool Start_at_Zero, bool flat, bool auto)
            {
                Loaded_Filter = new double[6][];
                Loaded_Filter[0] = Pachyderm_Acoustic.Utilities.IR_Construction.Aurfilter_Directional(Direct, ISData, RTData, CO_Time_ms, targetFs, Rec_ID, Start_at_Zero, 0, 0, true, flat);
                Loaded_Filter[1] = Pachyderm_Acoustic.Utilities.IR_Construction.Aurfilter_Directional(Direct, ISData, RTData, CO_Time_ms, targetFs, Rec_ID, Start_at_Zero, 0, 180, true, flat);
                Loaded_Filter[2] = Pachyderm_Acoustic.Utilities.IR_Construction.Aurfilter_Directional(Direct, ISData, RTData, CO_Time_ms, targetFs, Rec_ID, Start_at_Zero, 0, 90, true, flat);
                Loaded_Filter[3] = Pachyderm_Acoustic.Utilities.IR_Construction.Aurfilter_Directional(Direct, ISData, RTData, CO_Time_ms, targetFs, Rec_ID, Start_at_Zero, 0, 270, true, flat);
                Loaded_Filter[4] = Pachyderm_Acoustic.Utilities.IR_Construction.Aurfilter_Directional(Direct, ISData, RTData, CO_Time_ms, targetFs, Rec_ID, Start_at_Zero, 90, 0, true, flat);
                Loaded_Filter[5] = Pachyderm_Acoustic.Utilities.IR_Construction.Aurfilter_Directional(Direct, ISData, RTData, CO_Time_ms, targetFs, Rec_ID, Start_at_Zero, -90, 0, true, flat);

                if (targetFs != Fs)
                {
                    if (targetFs == 44100)
                    {
                        var validHRIRs = new List<double[][]>();

                        for (int i = 0; i < Loaded_HRIR_44100.Length; i++)
                        {
                            var hrirCopy = new double[Loaded_HRIR_44100[i].Length][];
                            for (int ch = 0; ch < Loaded_HRIR_44100[i].Length; ch++)
                            {
                                hrirCopy[ch] = new double[Loaded_HRIR_44100[i][ch].Length];
                                Array.Copy(Loaded_HRIR_44100[i][ch], hrirCopy[ch], Loaded_HRIR_44100[i][ch].Length);
                            }
                            validHRIRs.Add(hrirCopy);
                        }

                        Loaded_HRIR = validHRIRs.ToArray();
                    }
                    else
                    {
                        var validHRIRs = new List<double[][]>();
                        for (int i = 0; i < DirsCT; i++)
                        {
                            int faceId = Face_Centroid_ID[i];
                            if (faceId == -1) continue;
                            var hrirResampled = new double[2][];

                            hrirResampled = Pach_SP_HRTF.ResampleHRIRWDL(
                                HRIR[faceId],
                                Fs,
                                targetFs
                            );

                            validHRIRs.Add(hrirResampled);
                        }
                        Loaded_HRIR = validHRIRs.ToArray();
                    }
                }
                else
                {
                    var validHRIRs = new List<double[][]>();

                    for (int i = 0; i < DirsCT; i++)
                    {
                        int faceId = Face_Centroid_ID[i];
                        if (faceId == -1) continue;

                        var hrirCopy = new double[HRIR[faceId].Length][];

                        for (int ch = 0; ch < HRIR[faceId].Length; ch++)
                        {
                            hrirCopy[ch] = new double[HRIR[faceId][ch].Length];
                            for (int k = 0; k < HRIR[faceId][ch].Length; k++)
                            {
                                hrirCopy[ch][k] = HRIR[faceId][ch][k];
                            }
                        }

                        validHRIRs.Add(hrirCopy);
                    }

                    Loaded_HRIR = validHRIRs.ToArray();
                }

                Pach_SP_HRTF.ApplySystemCompensation(Loaded_HRIR, Directions, Fs, 0, sysCompSettings, auto);
                Pach_SP_HRTF.ShiftHRIRPairs(Loaded_HRIR, 0.8);
            }

            public double[][] Binaural_IR(double _azi, double _alt)
            {
                // Rotate the directional filters according to the given azimuth and elevation
                double[][] rotatedDirectionalFilters = PachTools.Rotate_Vector_Rose(Loaded_Filter, -_azi, -_alt, true);

                List<double[]> directionalSignalsList = new List<double[]>();

                // Build directional component signals from the rotated filters
                for (int i = 0; i < Directions.Length; i++)
                {
                    double[] directionalSignal = Pach_SP_HRTF.BuildDirectionalComponent(i, rotatedDirectionalFilters, Directions, Translation);
                    directionalSignalsList.Add(directionalSignal);
                }

                double[][] directionalSignals = directionalSignalsList.ToArray();
                double[] dryDirectionalSignal = Pach_SP_HRTF.BuildDrySignal(directionalSignals);
                double dryRMS = Pach_SP_HRTF.ComputeRMS(dryDirectionalSignal);

                // Convolve each directional signal with its corresponding HRIR
                double[][][] convolvedSignals = new double[directionalSignals.Length][][];
                for (int idx = 0; idx < directionalSignals.Length; idx++)
                {
                    convolvedSignals[idx] = new double[2][];
                    convolvedSignals[idx][0] = Pach_SP.FFT_Convolution_double(directionalSignals[idx], Loaded_HRIR[idx][0], 0);
                    convolvedSignals[idx][1] = Pach_SP.FFT_Convolution_double(directionalSignals[idx], Loaded_HRIR[idx][1], 0);
                }

                // Sum across directions to get the final binaural signal
                double[][] Signal = Pach_SP_HRTF.SumAcrossDirections(convolvedSignals);
                Pach_SP_HRTF.NormaliseStereoByDryRMS(Signal, dryRMS);

                return Signal;
            }
        }
    }
}