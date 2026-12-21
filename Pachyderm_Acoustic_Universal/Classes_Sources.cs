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
using System.ComponentModel.Design.Serialization;
using System.Linq;
using Hare.Geometry;
using Pachyderm_Acoustic.Utilities;

namespace Pachyderm_Acoustic
{
    namespace Environment
    {
        /// <summary>
        /// Source object base class. Do not use this object directly.
        /// </summary>
        [Serializable]
        public abstract class Source
        {
            protected Point Center;
            protected double[] SPL = new double[8];
            protected double[] SourcePower = new double[8];
            protected string type = "";
            protected int S_ID = 0;
            public double Rho_C = 411.6;
            public bool IsSpeaker = false;
            public double[] SpeakerDelaySeconds = null;
            /// <summary>
            /// Most explicit constructor.
            /// </summary>
            /// <param name="power_In_db">Sound Power of the source</param>
            /// <param name="Source">Origin of the source</param>
            /// <param name="TotalRays_in">Number of rays </param>
            /// <param name="Broadband_Time"></param>
            /// <param name="ID">The identifier of the source</param>
            public Source(double[] power_In_db, Point Source, int ID, bool Third_Octave)
            {
                if (power_In_db == null || (power_In_db.Length != 8 && power_In_db.Length != 24))
                    throw new ArgumentException("A source spectrum must have 8 or 24 bands.", nameof(power_In_db));
                S_ID = ID;
                Center = Source;
                SourcePower = AcousticalMath.ConvertBandEnergy(power_In_db.Select(v => 1E-12 * Math.Pow(10, .1 * v)).ToArray(), Third_Octave);
                SPL = SourcePower.Select(v => 10 * Math.Log10(v / 1E-12)).ToArray();
            }

            /// <summary>
            /// Constructor assigns a default sound power level of 120 dB per octave.
            /// </summary>
            /// <param name="Source">Origin of the source</param>
            /// <param name="ID">The identifier of the source</param>
            /// <param name="Third_Octave">Is the simulation to be performed in third octaves?</param>
            public Source(Point Source, int ID, bool Third_Octave)
            {
                S_ID = ID;
                Center = Source;
                SourcePower = AcousticalMath.ConvertBandEnergy(Enumerable.Repeat(1.0, 8).ToArray(), Third_Octave);
                SPL = SourcePower.Select(v => 10 * Math.Log10(v / 1E-12)).ToArray();
            }

            public int BandCount { get { return SourcePower.Length; } }
            public bool ThirdOctave { get { return BandCount == 24; } }

            /// <summary>
            /// Copy the spectrum for a simulation without changing the supplied source.
            /// Geometry and directivity data are shared; the power arrays are independent.
            /// </summary>
            internal virtual Source ForBandResolution(bool thirdOctave)
            {
                Source copy = (Source)MemberwiseClone();
                copy.SetBandResolution(thirdOctave);
                return copy;
            }

            public virtual void SetBandResolution(bool thirdOctave)
            {
                SourcePower = AcousticalMath.ConvertBandEnergy(SourcePower, thirdOctave);
                SPL = SourcePower.Select(v => 10 * Math.Log10(v / 1E-12)).ToArray();
            }

            public virtual void AppendPts(ref List<Point> SPT)
            {
                SPT.Add(Origin);
            }

            /// <summary>
            /// get the sound power of the source by octave band.
            /// </summary>
            public virtual double[] SoundPower
            {
                get
                {
                    return SourcePower;
                }
                set
                {
                    SourcePower = value;
                }
            }

            public virtual double[] Dir_Filter(int threadid, int random, Vector Direction, int sample_frequency, int length_starttofinish)
            {
                double[] power = DirPower(threadid, random, Direction);
                double[] OUT = new double[power.Length];
                for (int oct = 0; oct < power.Length; oct++) OUT[oct] = Math.Sqrt(Math.Abs(power[oct]));
                return Audio.Pach_SP.Magnitude_Filter(OUT, sample_frequency, length_starttofinish, threadid);
            }

            /// <summary>
            /// Provides source power. (Deterministic Only)
            /// </summary>
            /// <param name="threadid"></param>
            /// <param name="random"></param>
            /// <param name="Direction"></param>
            /// <returns></returns>
            public virtual double[] DirPower(int threadid, int random, Vector Direction)
            {
                return SourcePower.Clone() as double[];
            }

            /// <summary>
            /// Provides source power. (Deterministic Only)
            /// </summary>
            /// <param name="threadid"></param>
            /// <param name="random"></param>
            /// <param name="Direction"></param>
            /// <returns></returns>
            public virtual double[] DirPressure(int threadid, int random, Vector Direction)
            {
                double[] H = SourcePower.Clone() as double[];
                for (int i = 0; i < H.Length; i++) H[i] = AcousticalMath.Pressure_Intensity(H[i], this.Rho_C);
                return H;
            }

            /// <summary>
            /// Sound Power Level of the Source. Octave 8 yields the logarithmic sum of all sound power levels.
            /// </summary>
            /// <param name="octave"></param>
            /// <returns></returns>
            public virtual double SWL(int octave)
            {
                if (octave < SPL.Length) return SPL[octave];
                return 10 * Math.Log10(SourcePower.Sum() / 1E-12);
            }

            public virtual double[] SWL()
            {
                return SPL.Clone() as double[];
            }

            public virtual int Revolution_Period()
            {
                return 80; //Default value for the revolution period - rays per revolution.
            }

            /// <summary>
            /// The list of directions. For stochastic calculations only.
            /// </summary>
            public abstract BroadRay Directions(int thread, ref Random random);
            public abstract BroadRay Directions(int thread, ref Random random, int[] Octaves);
            
            /// <summary>
            /// The Origin of the source.
            /// </summary>
            /// <returns></returns>
            public Point Origin
            {
                get
                {
                    return Center;
                }
            }

            public virtual string Type()
            {
                return type;
            }   
        
            public int Source_ID()
            {
                return S_ID;
            }

            public virtual void Lighten()
            { }
        }

        /// <summary>
        /// source object based on a random number generator.
        /// </summary>
        [Serializable]
        public class RandomSource: Source
        {
            public RandomSource(double[] power_in_db, Point Source, int ID, bool third_octave)
                :base(power_in_db, Source, ID, third_octave)
            {
                type = "PseudoRandom";
            }

            public override BroadRay Directions(int thread, ref Random random)
            {
                double Theta = random.NextDouble() * 2 * System.Math.PI;
                double Phi = random.NextDouble() * 2 * System.Math.PI;
                Vector Direction = new Vector(Math.Sin(Theta) * Math.Cos(Phi), Math.Sin(Theta) * Math.Sin(Phi), Math.Cos(Theta));

                BroadRay B = BroadRayPool.Instance.new_BroadRay(Origin.x, Origin.y, Origin.z, Direction.dx, Direction.dy, Direction.dz, random.Next(), thread, DirPower(thread, random.Next(), Direction), 0, Source_ID());
                return B;
            }

            public override BroadRay Directions(int thread, ref Random random, int[] Octaves)
            {
                double Theta = random.NextDouble() * 2 * System.Math.PI;
                double Phi = random.NextDouble() * 2 * System.Math.PI;
                Vector Direction = new Vector(Math.Sin(Theta) * Math.Cos(Phi), Math.Sin(Theta) * Math.Sin(Phi), Math.Cos(Theta));

                //BroadRay B = new BroadRay(Origin.x, Origin.y, Origin.z, Direction.dx, Direction.dy, Direction.dz, random.Next(), thread, DirPower(thread, random.Next(), Direction), 0, Source_ID(), Octaves);
                BroadRay B = BroadRayPool.Instance.new_BroadRay(Origin.x, Origin.y, Origin.z, Direction.dx, Direction.dy, Direction.dz, random.Next(), thread, DirPower(thread, random.Next(), Direction), 0, Source_ID(), Octaves);
                return B;
            }
        }

        /// <summary>
        /// source object based on the equal area faces of a geodesic sphere.
        /// </summary>
        [Serializable]
        public class GeodesicSource : Source
        {
            protected Topology T;
            int Fnum = 0;
            protected int rayct = -1;
            
            public GeodesicSource(double[] power_in_db, Point Source, int ID, bool Third_Octave)
                :base(power_in_db, Source, ID, Third_Octave)
            {
                Random RAND = new Random();
                type = "Geodesic";
                GeoSphere(1);
            }

            /// <summary>
            /// creates a geodesic sphere.
            /// </summary>
            /// <param name="order"></param>
            public void GeoSphere(int order)
            {
                double sqr5 = System.Math.Sqrt(5.0);
                double phi = (1.0 + sqr5) * 0.5; // golden ratio
                double ratio = System.Math.Sqrt(10.0 + (2.0 * sqr5)) / (4.0 * phi);
                double a = (.25 / ratio) * 0.5;
                double b = (.25 / ratio) / (2.0 * phi);

                // Define the icosahedron's 12 vertices
                Vector P0 = new Vector(0, b, -a);
                Vector P1 = new Vector(b, a, 0);
                Vector P2 = new Vector(-b, a, 0);
                Vector P3 = new Vector(0, b, a);
                Vector P4 = new Vector(0, -b, a);
                Vector P5 = new Vector(-a, 0, b);
                Vector P6 = new Vector(0, -b, -a);
                Vector P7 = new Vector(a, 0, -b);
                Vector P8 = new Vector(a, 0, b);
                Vector P9 = new Vector(-a, 0, -b);
                Vector P10 = new Vector(b, -a, 0);
                Vector P11 = new Vector(-b, -a, 0);

                P0.Normalize();
                P1.Normalize();
                P2.Normalize();
                P3.Normalize();
                P4.Normalize();
                P5.Normalize();
                P6.Normalize();
                P7.Normalize();
                P8.Normalize();
                P9.Normalize();
                P10.Normalize();
                P11.Normalize();

                Hare.Geometry.Point[][] P = new Hare.Geometry.Point[20 * (int)Math.Pow(4, order)][];

                //Create the icosahedron's 20 triangular faces
                triangle(P0, P1, P2, 0, order, ref P);
                triangle(P3, P2, P1, 0, order, ref P);
                triangle(P3, P4, P5, 0, order, ref P);
                triangle(P3, P8, P4, 0, order, ref P);
                triangle(P0, P6, P7, 0, order, ref P);
                triangle(P0, P9, P6, 0, order, ref P);
                triangle(P4, P10, P11, 0, order, ref P);
                triangle(P6, P11, P10, 0, order, ref P);
                triangle(P2, P5, P9, 0, order, ref P);
                triangle(P11, P9, P5, 0, order, ref P);
                triangle(P1, P7, P8, 0, order, ref P);
                triangle(P10, P8, P7, 0, order, ref P);
                triangle(P3, P5, P2, 0, order, ref P);
                triangle(P3, P1, P8, 0, order, ref P);
                triangle(P0, P2, P9, 0, order, ref P);
                triangle(P0, P7, P1, 0, order, ref P);
                triangle(P6, P9, P11, 0, order, ref P);
                triangle(P6, P10, P7, 0, order, ref P);
                triangle(P4, P11, P5, 0, order, ref P);
                triangle(P4, P8, P10, 0, order, ref P);

                T = new Topology(P);
            }
            
            private void triangle(Vector P0, Vector P1, Vector P2, int Ord, int max, ref Hare.Geometry.Point[][] P)
            {
                if (Ord < max)
                {
                    Vector P3 = (P0 + P1) / 2;
                    P3.Normalize();
                    
                    Vector P4 = (P1 + P2) / 2;
                    P4.Normalize();
                    
                    Vector P5 = (P2 + P0) / 2;
                    P5.Normalize();
                    
                    this.triangle(P0, P3, P5, Ord + 1, max, ref P);
                    this.triangle(P1, P4, P3, Ord + 1, max, ref P);
                    this.triangle(P2, P5, P4, Ord + 1, max, ref P);
                    this.triangle(P3, P4, P5, Ord + 1, max, ref P);
                }
                else
                {
                    P[Fnum] = new Hare.Geometry.Point[3]{new Point(P0.dx, P0.dy, P0.dz), new Point(P1.dx, P1.dy, P1.dz), new Point(P2.dx, P2.dy, P2.dz)};
                    Fnum++;
                }
            }

            public override BroadRay Directions(int thread, ref Random random)
            {
                lock (ctlock)
                {
                    rayct++;
                    Hare.Geometry.Point Pt = T.Polys[rayct % T.Polygon_Count].GetRandomPoint(random.NextDouble(), random.NextDouble(), 0);
                    Hare.Geometry.Vector P = new Vector(Pt.x, Pt.y, Pt.z);
                    P.Normalize();
                    return BroadRayPool.Instance.new_BroadRay(Origin.x, Origin.y, Origin.z, P.dx, P.dy, P.dz, random.Next(), thread, DirPower(thread, random.Next(), P), 0, Source_ID()); //Provides divided Power[stochastic]
                }
            }

            object ctlock = new object();
            public override BroadRay Directions(int thread, ref Random random, int[] Octaves)
            {
                Hare.Geometry.Point Pt;
                lock (ctlock)
                {
                    rayct++;
                    Pt = T.Polys[rayct % T.Polygon_Count].GetRandomPoint(random.NextDouble(), random.NextDouble(), 0);
                }
                Hare.Geometry.Vector P = new Vector(Pt.x, Pt.y, Pt.z);
                P.Normalize();

                //return new BroadRay(Origin.x, Origin.y, Origin.z, P.dx, P.dy, P.dz, random.Next(), thread, DirPower(thread, random.Next(), P), 0, Source_ID(), Octaves); //Provides divided Power[stochastic]
                return BroadRayPool.Instance.new_BroadRay(Origin.x, Origin.y, Origin.z, P.dx, P.dy, P.dz, random.Next(), thread, DirPower(thread, random.Next(), P), 0, Source_ID(), Octaves); //Provides divided Power[stochastic]
            }
        }

        [Serializable]
        public class DirectionalSource : GeodesicSource
        {
            Balloon _S;
            // Keep the native spectrum for octave directivity weighting after band conversion.
            readonly double[] directivityReferenceLevels;
            Hare.Geometry.Voxel_Grid Balloon;

            public DirectionalSource(Balloon S, double[] power_in_db, Point Source, int[] Bands, int ID, bool Third_Oct)
                :base(power_in_db, Source, ID, Third_Oct)
            {
                _S = S;
                directivityReferenceLevels = (double[])power_in_db.Clone();
                for (int oct = 0; oct < 8; oct++)
                {
                    if (oct < Bands[0] || oct > Bands[1])
                    {
                        for (int t = 0; t < (ThirdOctave ? 3 : 1); t++)
                        {
                            int band = ThirdOctave ? 3 * oct + t : oct;
                            base.SourcePower[band] = 0;
                            base.SPL[band] = 0;
                        }
                    }
                }

                type = "Directional";
                //Balloon = new Voxel_Grid(S.Balloons(new double[8] {120,120,120,120,120,120,120,120}), 1);
                ///Testing///
                //Utilities.PachTools.Plot_Hare_Topology(Balloon.Model[0]);
                //Utilities.PachTools.Plot_Hare_Topology(Balloon.Model[1]);
                //Utilities.PachTools.Plot_Hare_Topology(Balloon.Model[2]);
                //Utilities.PachTools.Plot_Hare_Topology(Balloon.Model[3]); 
                //Utilities.PachTools.Plot_Hare_Topology(Balloon.Model[4]);
                //Utilities.PachTools.Plot_Hare_Topology(Balloon.Model[5]);
                //Utilities.PachTools.Plot_Hare_Topology(Balloon.Model[6]);
                //Utilities.PachTools.Plot_Hare_Topology(Balloon.Model[7]);
                /////////////
            }



            /// <summary>
            /// Provides a ray from the source. (Stochastic only)
            /// </summary>
            /// <param name="index"></param>
            /// <param name="thread"></param>
            /// <param name="random"></param>
            /// <returns></returns>
            public override BroadRay Directions(int thread, ref Random random)
            {
                lock (balloonlock)
                {
                    if (Balloon == null || Balloon.Model.Length != BandCount) Balloon = new Voxel_Grid(_S.Balloons(Enumerable.Repeat(120.0, BandCount).ToArray(), directivityReferenceLevels), 1);
                }
                X_Event X = new X_Event();

                double[] RayPower = new double[BandCount];

                Hare.Geometry.Point Pt = T.Polys[++base.rayct % T.Polygon_Count].GetRandomPoint(random.NextDouble(), random.NextDouble(), 0);
                Hare.Geometry.Vector P = new Vector(Pt.x, Pt.y, Pt.z);
                P.Normalize();

                for (int oct = 0; oct < BandCount; oct++)
                {
                    if (SourcePower[oct] == 0)
                    {
                        RayPower[oct] = 0;
                    }
                    else
                    {
                        Balloon.Shoot(new Ray(new Hare.Geometry.Point(0, 0, 0), P, thread, random.Next()), oct, out X);
                        RayPower[oct] = SourcePower[oct] * 1E-12 * Math.Pow(10, .1 * X.t);
                    }
                }


                //return new BroadRay(Origin.x, Origin.y, Origin.z, P.dx, P.dy, P.dz, random.Next(), thread, RayPower, 0, Source_ID());
                return BroadRayPool.Instance.new_BroadRay(Origin.x, Origin.y, Origin.z, P.dx, P.dy, P.dz, random.Next(), thread, RayPower, 0, Source_ID());
            }

            object balloonlock = new object();

            /// <summary>
            /// Deterministic Source Power
            /// </summary>
            /// <param name="thread"></param>
            /// <param name="random"></param>
            /// <param name="DIR"></param>
            /// <returns></returns>
            public override double[] DirPower(int thread, int random, Vector DIR)
            {
                lock (balloonlock)
                {
                    if (Balloon == null || Balloon.Model.Length != BandCount) Balloon = new Voxel_Grid(_S.Balloons(Enumerable.Repeat(120.0, BandCount).ToArray(), directivityReferenceLevels), 1);
                }
                X_Event X = new X_Event();
                double[] RayPower = new double[BandCount];
                for (int oct = 0; oct < BandCount; oct++)
                {
                    if (SourcePower[oct] == 0)
                    {
                        RayPower[oct] = 0;
                    }
                    else
                    {
                        Balloon.Shoot(new Ray(new Hare.Geometry.Point(0, 0, 0), DIR, thread, random), oct, out X);
                        RayPower[oct] = SourcePower[oct] * 1E-12 * Math.Pow(10, .1 * X.t);
                    }
                }

                return RayPower;
            }

            public override double[] DirPressure(int threadid, int random, Vector Direction)
            {
                double[] H = DirPower (threadid, random, Direction);
                for (int i = 0; i < H.Length; i++) H[i] = AcousticalMath.Pressure_Intensity(H[i], this.Rho_C);
                return H;
            }

            internal override Source ForBandResolution(bool thirdOctave)
            {
                DirectionalSource copy = (DirectionalSource)base.ForBandResolution(thirdOctave);
                copy.Balloon = null;
                copy.balloonlock = new object();
                return copy;
            }

            public override void SetBandResolution(bool thirdOctave)
            {
                base.SetBandResolution(thirdOctave);
                Balloon = null;
            }

            public override void Lighten()
            {
                base.Lighten();
                _S = null;
                //GC.Collect();
            }
        }

        /// <summary>
        /// source object based on the vertices of a geodesic sphere.
        /// </summary>
        [Serializable]
        public class GeodesicMeshSource : Source
        {
            public Topology T;
            Hare.Geometry.Point[][] P;
            int Fnum = 0;
            int ct = 0;

            public GeodesicMeshSource(double[] power_in_db, Point Source, int MinRays, int ID, bool Third_Octave)
                : base(power_in_db, Source, ID, Third_Octave)
            {
                Random RAND = new Random();
                type = "Geodesic";
                int j = 2;
                while(true)
                {
                    Fnum = 0;
                    j++;
                    GeoSphere(j);
                    if (T.Vertex_Count > MinRays) break;
                }
            }

            /// <summary>
            /// creates a geodesic sphere.
            /// </summary>
            /// <param name="order"></param>
            public void GeoSphere(int order)
            {
                double sqr5 = System.Math.Sqrt(5.0);
                double phi = (1.0 + sqr5) * 0.5; // golden ratio
                double ratio = System.Math.Sqrt(10.0 + (2.0 * sqr5)) / (4.0 * phi);
                double a = (.25 / ratio) * 0.5;
                double b = (.25 / ratio) / (2.0 * phi);

                // Define the icosahedron's 12 vertices
                Vector P0 = new Vector(0, b, -a);
                Vector P1 = new Vector(b, a, 0);
                Vector P2 = new Vector(-b, a, 0);
                Vector P3 = new Vector(0, b, a);
                Vector P4 = new Vector(0, -b, a);
                Vector P5 = new Vector(-a, 0, b);
                Vector P6 = new Vector(0, -b, -a);
                Vector P7 = new Vector(a, 0, -b);
                Vector P8 = new Vector(a, 0, b);
                Vector P9 = new Vector(-a, 0, -b);
                Vector P10 = new Vector(b, -a, 0);
                Vector P11 = new Vector(-b, -a, 0);

                P0.Normalize();
                P1.Normalize();
                P2.Normalize();
                P3.Normalize();
                P4.Normalize();
                P5.Normalize();
                P6.Normalize();
                P7.Normalize();
                P8.Normalize();
                P9.Normalize();
                P10.Normalize();
                P11.Normalize();

                P = new Hare.Geometry.Point[20 * (int)Math.Pow(4, order)][];

                //Create the icosahedron's 20 triangular faces
                triangle(P0, P1, P2, 0, order);
                triangle(P3, P2, P1, 0, order);
                triangle(P3, P4, P5, 0, order);
                triangle(P3, P8, P4, 0, order);
                triangle(P0, P6, P7, 0, order);
                triangle(P0, P9, P6, 0, order);
                triangle(P4, P10, P11, 0, order);
                triangle(P6, P11, P10, 0, order);
                triangle(P2, P5, P9, 0, order);
                triangle(P11, P9, P5, 0, order);
                triangle(P1, P7, P8, 0, order);
                triangle(P10, P8, P7, 0, order);
                triangle(P3, P5, P2, 0, order);
                triangle(P3, P1, P8, 0, order);
                triangle(P0, P2, P9, 0, order);
                triangle(P0, P7, P1, 0, order);
                triangle(P6, P9, P11, 0, order);
                triangle(P6, P10, P7, 0, order);
                triangle(P4, P11, P5, 0, order);
                triangle(P4, P8, P10, 0, order);

                T = new Topology(P);
            }

            private void triangle(Vector P0, Vector P1, Vector P2, int Ord, int max)
            {
                if (Ord < max)
                {
                    //Vector P3 = (P0 + P1) / 2;
                    Vector P3 = new Vector(P0.dx + P1.dx, P0.dy + P1.dy, P0.dz + P1.dz);
                    P3.Normalize();

                    //Vector P4 = (P1 + P2) / 2;
                    Vector P4 = new Vector(P1.dx + P2.dx, P1.dy + P2.dy, P1.dz + P2.dz);
                    P4.Normalize();

                    //Vector P5 = (P2 + P0) / 2;
                    Vector P5 = new Vector(P2.dx + P0.dx, P2.dy + P0.dy, P2.dz + P0.dz);
                    P5.Normalize();

                    this.triangle(P0, P3, P5, Ord + 1, max);
                    this.triangle(P1, P4, P3, Ord + 1, max);
                    this.triangle(P2, P5, P4, Ord + 1, max);
                    this.triangle(P3, P4, P5, Ord + 1, max);
                }
                else
                {
                    P[Fnum] = new Hare.Geometry.Point[3] { new Point(P0.dx, P0.dy, P0.dz), new Point( P1.dx, P1.dy, P1.dz), new Point(P2.dx, P2.dy,P2.dz) };
                    Fnum++;
                }
            }

            private Vector Dir_Random(ref Random rnd)
            {
                Vector d = T.Polys[ct%T.Polygon_Count].GetRandomPoint(rnd.Next(), rnd.Next(), rnd.Next()) - Center;
                ct++;
                d.Normalize();
                return d;
            }

            public override BroadRay Directions(int thread, ref Random random)
            {
                Vector d = Dir_Random(ref random);
                return BroadRayPool.Instance.new_BroadRay(Origin.x, Origin.y, Origin.z, d.dx, d.dy, d.dz, random.Next(), thread, ThirdOctave ? (double[])SourcePower.Clone() : new double[8] { 1, 1, 1, 1, 1, 1, 1, 1 }, 0, Source_ID());
            }

            public override BroadRay Directions(int thread, ref Random random, int[] Octaves)
            {
                Vector d = Dir_Random(ref random);
                return BroadRayPool.Instance.new_BroadRay(Origin.x, Origin.y, Origin.z, d.dx, d.dy, d.dy, random.Next(), thread, ThirdOctave ? (double[])SourcePower.Clone() : new double[8] { 1, 1, 1, 1, 1, 1, 1, 1 }, 0, Source_ID(), Octaves);
            }
        }

        public class SourceCluster: Source
        {
            public List<Source> Sources = new List<Source>();
            private Source speakerRaySource = null;
            private Source[] rayEmitters = null;
            public Source SpeakerRaySource
            {
                get { return speakerRaySource; }
                set
                {
                    speakerRaySource = value;
                    rayEmitters = value == null ? null : new[] { value }.Concat(Sources.Where(source => !source.IsSpeaker)).ToArray();
                }
            }
            public bool CoherentSpeakers { get { return Sources.Any(source => source.IsSpeaker); } }
            internal int RayEmitterCount => rayEmitters?.Length ?? Sources.Count;
            
            public bool Third_Octave = false;
            int revolution;
            protected int rayct;

            public SourceCluster(List<Source> sources, int id, bool third_octave = false)
                :base(new double[8] { 0, 0, 0, 0, 0, 0, 0, 0 }, new Point(0,0,0), id, third_octave)
            {
                Third_Octave = third_octave;
                if (sources == null || sources.Count == 0) throw new ArgumentException("A source cluster requires at least one source.");
                Sources = sources.Select(source => source.ForBandResolution(third_octave)).ToList();
                for(int i = 0; i < Sources.Count; i++)
                {
                    Center += Sources[i].Origin;
                    for (int o = 0; o < BandCount; o++) this.SPL[o] = Math.Max(Sources[i].SWL()[o], SPL[o]);
                    for (int o = 0; o < BandCount; o++) this.SourcePower[o] = Math.Max(Sources[i].SoundPower[o], SourcePower[o]);
                    revolution += Sources[i].Revolution_Period();
                }
                Center /= Sources.Count;
                if (CoherentSpeakers || Sources.Any(source => source is LineSource))
                {
                    for (int band = 0; band < BandCount; band++)
                    {
                        SourcePower[band] = Sources.Sum(source => source.SoundPower[band]);
                        SPL[band] = 10 * Math.Log10(SourcePower[band] / 1E-12);
                    }
                }
                this.type = "Cluster";
                if (third_octave) SetBandResolution(true);
            }

            internal override Source ForBandResolution(bool thirdOctave)
            {
                SourceCluster copy = (SourceCluster)MemberwiseClone();
                copy.Sources = Sources.Select(source => source.ForBandResolution(thirdOctave)).ToList();
                copy.SpeakerRaySource = SpeakerRaySource?.ForBandResolution(thirdOctave);
                copy.SetBandResolution(thirdOctave);
                return copy;
            }

            /// <summary>Set total A-weighted speaker radiation, retaining spectral shape and element shading.
            /// Integrates the coherent ray balloon; independent members retain their original power.</summary>
            public double NormalizeSpeakerPower(double level_dBA)
            {
                if (double.IsNaN(level_dBA) || double.IsInfinity(level_dBA)) throw new ArgumentOutOfRangeException(nameof(level_dBA));
                return NormalizeSpeakerPower(null, level_dBA)[0];
            }

            /// <summary>Set radiated speaker power in each simulation band after gain shading.</summary>
            public double[] NormalizeSpeakerPower(double[] bandLevels, double? weightedLevel = null)
            {
                if (!weightedLevel.HasValue && (bandLevels == null || bandLevels.Length != BandCount || bandLevels.Any(value => double.IsNaN(value) || double.IsInfinity(value))))
                    throw new ArgumentException("Specify one finite sound power level per simulation band.", nameof(bandLevels));
                if (!CoherentSpeakers || SpeakerRaySource == null) throw new InvalidOperationException("Speaker normalization requires the coherent array balloon.");
                Source radiation = SpeakerRaySource.ForBandResolution(true);
                Topology sphere = Utilities.Geometry.GeoSphere(3).Model[0];
                double[] power = new double[24];
                double totalAngle = 0;
                for (int face = 0; face < sphere.Polygon_Count; face++)
                {
                    Point[] vertices = sphere.Polygon_Vertices(face);
                    Vector a = vertices[0] - new Point(0, 0, 0), b = vertices[1] - new Point(0, 0, 0), c = vertices[2] - new Point(0, 0, 0);
                    a.Normalize(); b.Normalize(); c.Normalize();
                    double determinant = a.dx * (b.dy * c.dz - b.dz * c.dy) + a.dy * (b.dz * c.dx - b.dx * c.dz) + a.dz * (b.dx * c.dy - b.dy * c.dx);
                    double denominator = 1 + a.dx * b.dx + a.dy * b.dy + a.dz * b.dz + b.dx * c.dx + b.dy * c.dy + b.dz * c.dz + c.dx * a.dx + c.dy * a.dy + c.dz * a.dz;
                    double angle = 2 * Math.Atan2(Math.Abs(determinant), denominator);
                    Vector direction = a + b + c;
                    direction.Normalize();
                    double[] directional = radiation.DirPower(0, face, direction);
                    for (int band = 0; band < power.Length; band++) power[band] += directional[band] * angle;
                    totalAngle += angle;
                }
                for (int band = 0; band < power.Length; band++) power[band] /= totalAngle;
                double[] simulationPower = AcousticalMath.ConvertBandEnergy(power, ThirdOctave);
                double maximum = simulationPower.Max();
                if (!(maximum > 0) || power.Any(value => double.IsNaN(value) || double.IsInfinity(value) || value < 0)) throw new InvalidOperationException("The array has no finite radiated power to normalize.");
                double currentLevel = weightedLevel.HasValue ? AcousticalMath.Sound_Pressure_Level_A(simulationPower.Select(value => 120 + 10 * Math.Log10(value / maximum)).ToArray()) - 120 + 10 * Math.Log10(maximum / 1E-12) : 0;
                double[] gain = weightedLevel.HasValue
                    ? Enumerable.Repeat(Math.Pow(10, (weightedLevel.Value - currentLevel) / 10), BandCount).ToArray()
                    : bandLevels.Select((value, band) => 1E-12 * Math.Pow(10, value / 10) / simulationPower[band]).ToArray();
                if (gain.Any(value => !(value > 0) || double.IsNaN(value) || double.IsInfinity(value))) throw new ArgumentOutOfRangeException(nameof(bandLevels), "A requested band has no radiated power or cannot be normalized.");
                foreach (Source source in Sources.Where(source => source.IsSpeaker).Concat(new[] { SpeakerRaySource }))
                {
                    source.SoundPower = source.SoundPower.Select((value, band) => value * gain[band]).ToArray();
                    source.SetBandResolution(source.ThirdOctave);
                }
                SourcePower = simulationPower.Select((value, band) => value * gain[band]).ToArray();
                for (int band = 0; band < BandCount; band++) SourcePower[band] += Sources.Where(source => !source.IsSpeaker).Sum(source => source.SoundPower[band]);
                SPL = SourcePower.Select(value => 10 * Math.Log10(value / 1E-12)).ToArray();
                return gain;
            }

            public override void SetBandResolution(bool thirdOctave)
            {
                base.SetBandResolution(thirdOctave);
                Third_Octave = thirdOctave;
                foreach (Source source in Sources) source.SetBandResolution(thirdOctave);
                SpeakerRaySource?.SetBandResolution(thirdOctave);
            }

            public override double[] DirPower(int threadid, int random, Vector Direction)
            {
                throw new InvalidOperationException();
            }

            public override double[] DirPressure(int threadid, int random, Vector Direction)
            {
                throw new InvalidOperationException();
            }

            public override void Lighten()
            {
                foreach (Source S in Sources)
                {
                    S.Lighten();
                }
            }

            public override BroadRay Directions(int thread, ref Random random)
            {
                if (SpeakerRaySource != null)
                {
                    return rayEmitters[(System.Threading.Interlocked.Increment(ref rayct) & int.MaxValue) % rayEmitters.Length].Directions(thread, ref random);
                }
                return Sources[(System.Threading.Interlocked.Increment(ref rayct) & int.MaxValue) % Sources.Count].Directions(thread, ref random);
            }

            public override BroadRay Directions(int thread, ref Random random, int[] Octaves)
            {
                if (SpeakerRaySource != null)
                {
                    return rayEmitters[(System.Threading.Interlocked.Increment(ref rayct) & int.MaxValue) % rayEmitters.Length].Directions(thread, ref random, Octaves);
                }
                return Sources[(System.Threading.Interlocked.Increment(ref rayct) & int.MaxValue) % Sources.Count].Directions(thread, ref random, Octaves);
            }

            public override void AppendPts(ref List<Point> SPT)
            {
                foreach (Source S in Sources)
                {
                    S.AppendPts(ref SPT);
                }   
            }

            public override int Revolution_Period()
            {
                if (rayEmitters != null) return rayEmitters.Sum(source => source.Revolution_Period());
                return revolution;
            }

            public override double[] Dir_Filter(int threadid, int random, Vector Direction, int sample_frequency, int length_starttofinish)
            {
                return base.Dir_Filter(threadid, random, Direction, sample_frequency, length_starttofinish);
            }
        }
    }
}
