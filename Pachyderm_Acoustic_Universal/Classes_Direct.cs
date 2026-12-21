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

using Hare.Geometry;
using Pachyderm_Acoustic.Environment;
using Pachyderm_Acoustic.Utilities;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading.Tasks;

namespace Pachyderm_Acoustic
{
    /// <summary>
    /// This simulation type calculates the direct sound, and whether or not it is manifest in the impulse response (I.E. audible or obstructed...).
    /// </summary>
    public class Direct_Sound:Simulation_Type
    {
        public int BandCount { get { return SWL == null ? 8 : SWL.Length; } }
        public bool ThirdOctave { get { return BandCount == 24; } }
        public double[] OctaveSWL
        {
            get { return AcousticalMath.ConvertBandEnergy(SWL.Select(level => Math.Pow(10, level / 10) * 1E-12).ToArray(), false).Select(power => 10 * Math.Log10(power / 1E-12)).ToArray(); }
        }

        public Source Src;
        private List<Hare.Geometry.Point> Receiver;
        public double CO_Time;
        public int SampleFreq;
        private Scene Room;
        private double C_Sound;
        public double[] SWL;
        public double Delay_ms;
        public string type;
        public bool[] Validity;//[Rec]
        public double[][][] Io;//[Rec][Oct][Time_ms]
        public double[][] F;//[Rec][Time_ms]
        public double[][][] Fdir;//[Rec][direction][Time_ms] (0 for x+, 1 for x-, 2 for y+, 3 for y-, 4 for z+, 5 for z-)
        public float[][,,] Dir_Rec_Pos;//[receiver][oct, sample, axis]
        public float[][,,] Dir_Rec_Neg;//[receiver][oct, sample, axis]
        public double[] Time_Pt;//[Rec]
        public int[] Oct_choice;
        public double[] Rho_C;
        public bool Screen_atten = false;
        public bool ScreenPerimeterLookup { get; set; }
        public bool ScreenThreeDirections { get; set; }
        public bool SPL_Only = false;
        private double trib = 1;
        System.Threading.Thread T;
        private int current_Receiver;
        private int filter_Receiver;
        private bool creatingFilters;
        private bool mappingReceiver;
        public Coherent_Source_Waveforms SourceWaveforms { get; set; }
        internal int PressureOriginSample(int sampleFrequency)
        {
            return SourceWaveforms != null ? (int)Math.Round(SourceWaveforms.TimeOriginSeconds * sampleFrequency) :
                Audio.Pach_SP.Filter is Audio.Pach_SP.Linear_Phase_System ? 8192 : 0;
        }
        private sealed class SpeakerArrival
        {
            public int SourceIndex = -1;
            public double Time;
            public double[] Pressure, Delays;
            public Vector Direction;
            // Temporary reuse while building one receiver's filters; released afterwards.
            public bool ReuseResponse;
            public int ResponseRate, ResponseBand = -1;
            public double[] ResponseSWL, Response, DelayedResponse, BandResponse;
        }
        private List<SpeakerArrival>[] SpeakerArrivals;
        private double[][][] IndependentIo;
        private float[][,,] IndependentDirPositive, IndependentDirNegative;
        private double[][][] SpeakerBandPressure;
        public bool CoherentSpeakers { get { return SpeakerArrivals != null; } }
        internal double[][][] IncoherentIo { get { return IndependentIo; } }
        internal float[][,,] IncoherentDirPositive { get { return IndependentDirPositive; } }
        internal float[][,,] IncoherentDirNegative { get { return IndependentDirNegative; } }

        /// <summary>
        /// This method copies the direct sound information to an open, writeable binary stream.
        /// </summary>
        /// <param name="BW->The Binary Writer to which the direct sound will be written.</param>
        public void Write_Data(ref System.IO.BinaryWriter BW)
        {
            //1. Write an indicator to signify that there is direct sound data
            if (CoherentSpeakers && IndependentIo == null) Create_Filter();
            BW.Write(CoherentSpeakers ? SourceWaveforms == null ? "Direct_Sound coherent sourcedata" : "Direct_Sound coherent sourcephase" : "Direct_Sound w sourcedata");
            if (CoherentSpeakers && SourceWaveforms != null) SourceWaveforms.Write_Data(BW);

            //2. Write strength reference data
            //Deprecated at V 2.0.
            
            //2.1 Write source data - type and SWL
            BW.Write(type); //string (delimited by Colons.)
            for (int o = 0; o < SWL.Length; o++)
            {
                BW.Write(SWL[o]); //double
            }
            BW.Write(Delay_ms);

            for (int q = 0; q < Receiver.Count; q++)
            {
                //2.2 Write number of Source Pts (No_of_pts).
                //if (Duration_ms > 1) { BW.Write(Duration_ms); }
                BW.Write(Io[q][0].Length);

                //3. Write the validity of the direct sound
                BW.Write(Validity[q]);
                //4. Write the Time point
                BW.Write(Time(q));
                for (int time = 0; time < Io[q][0].Length; time++)
                {
                    //5. Write all Energy data
                    for (int band = 0; band < BandCount; band++) BW.Write(Io[q][band][time]);

                    //5c. Write all directional data
                    for (int oct = 0; oct < BandCount; oct++) for (int dir = 0; dir < 3; dir++)
                        {
                            BW.Write(Dir_Rec_Pos[q][oct, time, dir]);
                            BW.Write(Dir_Rec_Neg[q][oct, time, dir]);
                        }
                }
            }
            if (CoherentSpeakers)
                for (int receiver = 0; receiver < Receiver.Count; receiver++)
                {
                    BW.Write(IndependentIo[receiver][0].Length);
                    for (int sample = 0; sample < IndependentIo[receiver][0].Length; sample++)
                        for (int band = 0; band < BandCount; band++)
                        {
                            BW.Write(IndependentIo[receiver][band][sample]);
                            for (int axis = 0; axis < 3; axis++)
                            {
                                BW.Write(IndependentDirPositive[receiver][band, sample, axis]);
                                BW.Write(IndependentDirNegative[receiver][band, sample, axis]);
                            }
                        }
                    BW.Write(SpeakerArrivals[receiver].Count);
                    foreach (SpeakerArrival arrival in SpeakerArrivals[receiver])
                    {
                        if (SourceWaveforms != null) BW.Write(arrival.SourceIndex);
                        BW.Write(arrival.Time);
                        foreach (double pressure in arrival.Pressure) BW.Write(pressure);
                        BW.Write(arrival.Delays.Length);
                        foreach (double delay in arrival.Delays) BW.Write(delay);
                        BW.Write(arrival.Direction.dx); BW.Write(arrival.Direction.dy); BW.Write(arrival.Direction.dz);
                    }
                }
        }

        /// <summary>
        /// This method fills out a direct sound object with the minimum information from a .pac1 file. The Binary Reader must be set to a point where the method can read the direct sound data without any adjustment.
        /// </summary>
        /// <param name="BR">The open BinaryReader object</param>
        /// <param name="Rec_CT">The number of receivers the direct sound was calculated for.</param>
        /// <returns>The completed direct sound simulation type.</returns>
        public static Direct_Sound Read_Data(ref System.IO.BinaryReader BR, IEnumerable<Hare.Geometry.Point> RecPts, Hare.Geometry.Point SrcPt, double[] Rho_C, bool Third_Oct, string Version)
        {
            return Read_Data(ref BR, RecPts, SrcPt, Rho_C, Third_Oct, Version, 44100);
        }

        public static Direct_Sound Read_Data(ref System.IO.BinaryReader BR, IEnumerable<Hare.Geometry.Point> RecPts, Hare.Geometry.Point SrcPt, double[] Rho_C, bool Third_Oct, string Version, int sampleFrequency)
        {
            return Read_Data(ref BR, RecPts, SrcPt, Rho_C, Third_Oct, Version, sampleFrequency, false);
        }

        public static Direct_Sound Read_Data(ref System.IO.BinaryReader BR, IEnumerable<Hare.Geometry.Point> RecPts, Hare.Geometry.Point SrcPt, double[] Rho_C, bool Third_Oct, string Version, int sampleFrequency, bool coherentSpeakers)
        {
            return Read_Data(ref BR, RecPts, SrcPt, Rho_C, Third_Oct, Version, sampleFrequency, coherentSpeakers, false);
        }

        internal static Direct_Sound Read_Data(ref System.IO.BinaryReader BR, IEnumerable<Hare.Geometry.Point> RecPts, Hare.Geometry.Point SrcPt, double[] Rho_C, bool Third_Oct, string Version, int sampleFrequency, bool coherentSpeakers, bool sourcePhase)
        {
            Direct_Sound D = new Direct_Sound();
            if (sourcePhase) D.SourceWaveforms = Coherent_Source_Waveforms.Read_Data(BR);
            D.SampleFreq = sampleFrequency;
            int no_of_bands = Third_Oct ? 24 : 8;
            D.Receiver = RecPts.ToList<Hare.Geometry.Point>(); //new Receiver_Bank(RecPts, SrcPt, 343, new double[] { 0, 0, 0, 0, 0, 0, 0, 0 }, 0, 1000, 0, Receiver_Bank.Type.Stationary);
            int Rec_Ct = D.Receiver.Count;//RecPts.Count<Rhino.Geometry.Point3d>();
            D.Rho_C = Rho_C;
            //2. Write strength reference data
            //Pre 2.0, 8 doubles.
            if (double.Parse(Version.Substring(0, 3), System.Globalization.CultureInfo.InvariantCulture) < 2.0)
            {
                for(int i = 0; i < 8; i++) BR.ReadDouble();
            }
            ////Duration_ms = 1;
            //TODO Add version 1.5 and greater Source direction. (oops)
            if (double.Parse(Version.Substring(0, 3), System.Globalization.CultureInfo.InvariantCulture) >= 1.1)
            {
                //2.1 Write source data - type and SWL
                string[] typestring = BR.ReadString().Split(':'); //string
                D.type = typestring[0];
                //if (typestring.Length > 1 && typestring[1] == "Histogram") 
                //{
                    //2.2 Write number of samples
                    ////Duration_ms = BR.ReadInt32();
                //}
                D.SWL = new double[no_of_bands];
                for (int o = 0; o < no_of_bands; o++)
                {
                    D.SWL[o] = BR.ReadDouble(); //double
                }
                if (double.Parse(Version.Substring(0, 3), System.Globalization.CultureInfo.InvariantCulture) >= 2.0)
                {
                    D.Delay_ms = BR.ReadDouble();
                }
                else
                {
                    D.Delay_ms = 0;
                }
            }
            else 
            {
                D.type = "Geodesic Source";
                    D.SWL = new double[]{120, 120, 120, 120, 120, 120, 120, 120};
                    D.Delay_ms = 0;
            }

            D.Src = new GeodesicSource(D.SWL, SrcPt, 0, Third_Oct);
            D.Validity = new Boolean[RecPts.Count<Hare.Geometry.Point>()];
            D.Time_Pt = new double[RecPts.Count<Hare.Geometry.Point>()];
            D.Io = new double[RecPts.Count<Hare.Geometry.Point>()][][];
            D.Dir_Rec_Pos = new float[RecPts.Count<Hare.Geometry.Point>()][,,];
            D.Dir_Rec_Neg = new float[RecPts.Count<Hare.Geometry.Point>()][,,];

            double v = double.Parse(Version.Substring(0, 3), System.Globalization.CultureInfo.InvariantCulture);


            for (int q = 0; q < RecPts.Count<Hare.Geometry.Point>(); q++)
            {
                //2.2 Write number of samples
                int no_of_samples = BR.ReadInt32();

                //3. Write the validity of the direct sound
                D.Validity[q] = BR.ReadBoolean();
                //4. Write the Time point
                D.Time_Pt[q] = BR.ReadDouble();
                D.Io[q] = new double[no_of_bands + 1][];
                D.Dir_Rec_Pos[q] = new float[no_of_bands, no_of_samples, 3];
                D.Dir_Rec_Neg[q] = new float[no_of_bands, no_of_samples, 3];

                for (int oct = 0; oct < no_of_bands; oct++)
                {
                    D.Io[q][oct] = new double[no_of_samples];
                }

                D.Io[q][no_of_bands] = new double[no_of_samples];

                for (int s = 0; s < no_of_samples; s++)
                {
                    //5a. Write all Energy data
                    for (int i = 0; i < no_of_bands; i++)
                    {
                        D.Io[q][i][s] = BR.ReadDouble();
                        D.Io[q][no_of_bands][s] += D.Io[q][i][s];
                    }

                    if (v == 1.7)
                    {
                        //5b. Write all Pressure Data
                        //Real
                        //Imag
                        for(int i = 0; i < 16; i++) BR.ReadSingle();    
                    }
                    //5c. Write all directional data
                    for (int oct = 0; oct < no_of_bands; oct++) for (int dir = 0; dir < 3; dir++)
                        {
                            D.Dir_Rec_Pos[q][oct,s,dir] = BR.ReadSingle();
                            D.Dir_Rec_Neg[q][oct,s,dir] = BR.ReadSingle();
                        }
                }
            }

            if (coherentSpeakers)
            {
                D.IndependentIo = new double[Rec_Ct][][];
                D.IndependentDirPositive = new float[Rec_Ct][,,];
                D.IndependentDirNegative = new float[Rec_Ct][,,];
                D.SpeakerArrivals = new List<SpeakerArrival>[Rec_Ct];
                for (int receiver = 0; receiver < Rec_Ct; receiver++)
                {
                    int samples = BR.ReadInt32();
                    D.IndependentIo[receiver] = Enumerable.Range(0, no_of_bands).Select(band => new double[samples]).ToArray();
                    D.IndependentDirPositive[receiver] = new float[no_of_bands, samples, 3];
                    D.IndependentDirNegative[receiver] = new float[no_of_bands, samples, 3];
                    for (int sample = 0; sample < samples; sample++)
                        for (int band = 0; band < no_of_bands; band++)
                        {
                            D.IndependentIo[receiver][band][sample] = BR.ReadDouble();
                            for (int axis = 0; axis < 3; axis++)
                            {
                                D.IndependentDirPositive[receiver][band, sample, axis] = BR.ReadSingle();
                                D.IndependentDirNegative[receiver][band, sample, axis] = BR.ReadSingle();
                            }
                        }
                    D.SpeakerArrivals[receiver] = new List<SpeakerArrival>();
                    int count = BR.ReadInt32();
                    for (int index = 0; index < count; index++)
                    {
                        SpeakerArrival arrival = new SpeakerArrival { SourceIndex = sourcePhase ? BR.ReadInt32() : -1, Time = BR.ReadDouble(), Pressure = new double[no_of_bands] };
                        for (int band = 0; band < no_of_bands; band++) arrival.Pressure[band] = BR.ReadDouble();
                        int delays = BR.ReadInt32();
                        if (delays != 1 && delays != 8 && delays != 24) throw new System.IO.InvalidDataException("Invalid speaker-delay band count.");
                        arrival.Delays = new double[delays];
                        for (int band = 0; band < delays; band++) arrival.Delays[band] = BR.ReadDouble();
                        arrival.Direction = new Vector(BR.ReadDouble(), BR.ReadDouble(), BR.ReadDouble());
                        D.SpeakerArrivals[receiver].Add(arrival);
                    }
                }
            }
            D.Create_Filter();

            return D;
        }
         
        private Direct_Sound() 
        {
        }

        /// <summary>
        /// Direct sound constructor. This prepares the simulation to run. 
        /// </summary>
        /// <param name="Src_in">The sound source</param>
        /// <param name="Rec_in">The collection of receivers</param>
        /// <param name="Room_in">The acoustical scene to render</param>
        /// <param name="Octaves">Spectral band indices: 0-7 for octave, 0-23 for third octave.</param>
        public Direct_Sound(Source Src_in, Receiver_Bank Rec_in, Scene Room_in, int[] Octaves, bool ScreenCalc = false, bool SPL_Only = false)
        {
            this.SPL_Only = SPL_Only;
            mappingReceiver = Rec_in is PachMapReceiver;
            Screen_atten = ScreenCalc;
            type = Src_in.Type();
            Validity = new bool[Rec_in.Count];//[Rec_in.Count];
            Io = new double[Rec_in.Count][][];//[Rec_in.Count][t,8];
            Time_Pt = new double[Rec_in.Count];//[Rec_in.Count];
            Dir_Rec_Pos = new float[Rec_in.Count][,,];
            Dir_Rec_Neg = new float[Rec_in.Count][,,];
            Room = Room_in;
            C_Sound = Room_in.Sound_speed(0);
            SampleFreq = Rec_in.SampleRate;
            Src = Src_in.ForBandResolution(Rec_in.Third_Oct);
            this.CO_Time = Rec_in.CO_Time;
            Receiver = new List<Point>();
            Rho_C = new double[Rec_in.Count];

            if (Src_in is LineSource) trib /= (Src_in as LineSource).ElementsPerMeter;

            Point[] centers = (Rec_in as PachMapReceiver)?.Deterministic_Centers;
            for (int i = 0; i < Rec_in.Count; i++)
            {
                Point center = centers == null ? Rec_in.Origin(i) : centers[i];
                Rho_C[i] = Room.Rho_C(center);
                Receiver.Add(center);
            }
            SWL = Src.SWL();
            if (Octaves == null || Octaves.Length == 0 || Octaves.Any(band => band < 0 || band >= BandCount))
                throw new ArgumentOutOfRangeException(nameof(Octaves), "Select spectral band indices from 0 through " + (BandCount - 1) + ".");
            Oct_choice = Octaves.Distinct().ToArray();
        }

        /// <summary>
        /// A string to identify the type of simulation being run.
        /// </summary>
        /// <returns></returns>
        public override string Sim_Type()
        {
            return "Deterministic Direct Sound";
        }

        /// <summary>
        /// Called by Pach_RunSim_Command. Get a string describing the status of the simulation for display.
        /// </summary>
        /// <returns></returns>
        public override string ProgressMsg()
        {
            if (creatingFilters) return String.Format("Creating direct sound filters: receiver {0} of {1}...", filter_Receiver, Receiver.Count);
            int completed = System.Threading.Volatile.Read(ref current_Receiver);
            return String.Format("Calculating direct sound: receiver {0} of {1} ({2}% complete)...", completed, rec_count, Math.Round((double)completed/rec_count * 100,2) );
        }

        /// <summary>
        /// Inherited member. Divides the simulation into threads, and begins.
        /// </summary>
        public override void Begin()
        {
            System.Threading.ThreadStart TS = new System.Threading.ThreadStart(Calculate);
            T = new System.Threading.Thread(TS);
            T.Start();
        }

        private sealed class ScreenEdge
        {
            public Hare.Geometry.Edge Geometry;
            public Vector Axis, Across, Around;
            public double Length, OpenStart, OpenWidth;
            public double[] Transmission;
            public bool CanDiffract;

            public bool AllowsBend(Point from, Point to, out double start, out double sweep)
            {
                start = sweep = 0;
                if (Across == null) return true;

                Point a = Geometry.a;
                double fx = from.x - a.x, fy = from.y - a.y, fz = from.z - a.z;
                double tx = to.x - a.x, ty = to.y - a.y, tz = to.z - a.z;
                double sx = Hare_math.Dot(fx, fy, fz, Across.dx, Across.dy, Across.dz);
                double sy = Hare_math.Dot(fx, fy, fz, Around.dx, Around.dy, Around.dz);
                double rx = Hare_math.Dot(tx, ty, tz, Across.dx, Across.dy, Across.dz);
                double ry = Hare_math.Dot(tx, ty, tz, Around.dx, Around.dy, Around.dz);
                if ((sx == 0 && sy == 0) || (rx == 0 && ry == 0)) return true;

                const double angleTolerance = 1E-10;
                double circle = 2 * Math.PI;
                double s = (Math.Atan2(sy, sx) - OpenStart + 2 * circle) % circle;
                double r = (Math.Atan2(ry, rx) - OpenStart + 2 * circle) % circle;
                // A ray along a wedge face is grazing. Let the visibility test resolve it.
                if (s <= angleTolerance || r <= angleTolerance ||
                    Math.Abs(s - OpenWidth) <= angleTolerance || Math.Abs(r - OpenWidth) <= angleTolerance ||
                    s >= circle - angleTolerance || r >= circle - angleTolerance) return true;

                if (s > OpenWidth || r > OpenWidth || Math.Abs(s - r) < Math.PI - angleTolerance) return false;
                start = OpenStart + s;
                sweep = r - s;
                return true;
            }
        }

        private sealed class ScreenPerimeter
        {
            public Point Origin;
            public Vector Normal;
            public ScreenEdge[] Edges;
        }

        private sealed class ScreenProfiles
        {
            public Polygon_Scene Scene;
            public ScreenPerimeter[] Perimeters;
            public Dictionary<int, List<ScreenEdge>> ObjectEdges;
        }

        private sealed class ScreenSearch
        {
            public const int MaxFaceBends = 8, MaxFaceCandidates = 128, FaceRouteStride = MaxFaceBends + 2;
            public readonly List<(ScreenEdge Edge, Point Point, double LowerBound)> EdgePoints = new();
            public readonly PriorityQueue<(ScreenEdge Edge, Point Point, double Start, double Sweep, bool Minimum), double> Queue = new();
            public readonly Random RayIds = new();
            public readonly double[] Attenuation, ThirdOctaveFrequencies;
            public readonly ScreenProfiles Profiles;
            public readonly ScreenPerimeter[] FacePerimeters;
            public readonly PriorityQueue<(int Route, int Count, int Leg, ScreenEdge Edge, Point Point), double> FaceCandidates;
            public (ScreenEdge Edge, Point Point)[] FaceRoutes;
            public readonly List<(ScreenEdge Edge, Point Point, Vector Normal, double Along, double Offset)> DrapingEdges = new();
            public readonly List<(ScreenEdge Edge, Point Point, double Along, double Offset)> Drape = new();
            public readonly List<(ScreenEdge Edge, Point Point, double Along, double Offset)> ProfilePoints;
            public readonly HashSet<IReadOnlyList<ScreenEdge>> ProfileObstacles;

            public ScreenSearch(int bands, bool thirdOctave, ScreenProfiles profiles = null, ScreenPerimeter[] facePerimeters = null)
            {
                Attenuation = new double[bands];
                ThirdOctaveFrequencies = thirdOctave ? AcousticalMath.ThirdOctaveCenters() : null;
                Profiles = profiles;
                FacePerimeters = facePerimeters;
                if (facePerimeters != null) FaceCandidates = new();
                if (profiles != null)
                {
                    ProfilePoints = new();
                    ProfileObstacles = new();
                }
            }
        }

        private ScreenEdge[] PrepareScreenEdges(Polygon_Scene scene, Dictionary<Hare.Geometry.Edge, ScreenEdge> edgeLookup)
        {
            if (scene == null) return Array.Empty<ScreenEdge>();

            Hare.Geometry.Edge[] geometry = scene.Raw_Edge;
            const int edgesPerWorker = 2048;
            int workers = ScreenPerimeterLookup ? Math.Min(System.Environment.ProcessorCount, 1 + geometry.Length / edgesPerWorker) : 1;
            var groups = new List<ScreenEdge>[workers];

            void Classify(int worker)
            {
                var edges = groups[worker] = new List<ScreenEdge>();
                var faces = new List<double>();
                int first = (int)((long)geometry.Length * worker / workers);
                int end = (int)((long)geometry.Length * (worker + 1) / workers);
                for (int i = first; i < end; i++)
                {
                    ScreenEdge edge = PrepareScreenEdge(scene, geometry[i], faces, false);
                    if (edge != null) edges.Add(edge);
                }
            }

            if (workers == 1) Classify(0);
            else Parallel.For(0, workers, Classify);

            // Merge in Hare edge order for deterministic priority-queue ties.
            var result = new ScreenEdge[groups.Sum(group => group.Count)];
            int offset = 0;
            foreach (var group in groups)
            {
                group.CopyTo(result, offset);
                offset += group.Count;
                if (edgeLookup != null)
                    foreach (ScreenEdge edge in group) edgeLookup.Add(edge.Geometry, edge);
            }
            return result;
        }

        private ScreenEdge PrepareScreenEdge(Polygon_Scene scene, Hare.Geometry.Edge geometry, List<double> faces, bool includeNonDiffracting)
        {
            Vector axis = geometry.b - geometry.a;
            double length = axis.Length();
            if (length == 0) return null;

            axis /= length;
            Vector across = null, around = null;
            double[] edgeTransmission = null;
            faces.Clear();
            bool opaque = false, known = true;
            for (int i = 0; i < geometry.Polys.Count; i++)
            {
                Hare.Geometry.Polygon polygon = geometry.Polys[i];
                if (scene.IsTransmissive[polygon.Poly_ID])
                {
                    double[] transmission = scene.TransmissionSpectrum(polygon.Poly_ID, ThirdOctave);
                    if (transmission[0] > (edgeTransmission == null ? 0 : edgeTransmission[0])) edgeTransmission = transmission;
                    continue;
                }

                opaque = true;
                if (!known) continue;
                Vector tangent = geometry.Tangents[i];
                // Hare supplies a vector toward the face centroid. Confirm the shared
                // edge and the side of the face before using it to rule out a route.
                if (!polygon.Points.Contains(geometry.a) || !polygon.Points.Contains(geometry.b) ||
                    Math.Abs(tangent.Length() - 1) > 1E-10 ||
                    polygon.Points.Any(vertex => Hare_math.Dot(vertex - geometry.a, tangent) < -1E-8))
                {
                    known = false;
                    continue;
                }

                if (across == null)
                {
                    across = tangent;
                    around = Hare_math.Cross(axis, tangent);
                }

                double angle = Math.Atan2(Hare_math.Dot(tangent, around), Hare_math.Dot(tangent, across));
                faces.Add(angle < 0 ? angle + 2 * Math.PI : angle);
            }

            if (!opaque) return null;
            double openStart = 0, openWidth = 0;
            if (known)
            {
                faces.Sort();
                for (int i = 0; i < faces.Count; i++)
                {
                    double end = i + 1 == faces.Count ? faces[0] + 2 * Math.PI : faces[i + 1];
                    double width = end - faces[i];
                    if (width <= openWidth) continue;
                    openStart = faces[i];
                    openWidth = width;
                }
            }
            else across = null;

            bool canDiffract = !(known && openWidth <= Math.PI + 1E-10);
            if (!canDiffract && !includeNonDiffracting) return null;
            return new ScreenEdge
            {
                Geometry = geometry, Axis = axis, Length = length, Across = across, Around = around,
                Transmission = edgeTransmission, OpenStart = openStart, OpenWidth = openWidth, CanDiffract = canDiffract
            };
        }

        private ScreenPerimeter[] PrepareScreenPerimeters(Polygon_Scene scene, Dictionary<Hare.Geometry.Edge, ScreenEdge> edgeLookup)
        {
            var polygons = scene.Hare_Data.Polys;
            var perimeters = new ScreenPerimeter[polygons.Count];
            int[] components = new int[polygons.Count];
            Array.Fill(components, -1);
            const double planeTolerance = 1E-8;
            var members = new List<int>();
            var boundary = new List<ScreenEdge>();
            var degree = new Dictionary<int, int>();
            var faces = new List<double>();

            for (int seed = 0; seed < polygons.Count; seed++)
            {
                if (components[seed] >= 0 || scene.IsTransmissive[seed]) continue;
                var face = polygons[seed];
                Point origin = face.Points[0];
                Vector normal = face.Normal;
                members.Clear();
                members.Add(seed);
                boundary.Clear();
                degree.Clear();
                components[seed] = seed;
                bool valid = Math.Abs(normal.Length() - 1) <= planeTolerance &&
                    !face.Points.Any(point => Math.Abs(Hare_math.Dot(point - origin, normal)) > planeTolerance);

                for (int i = 0; i < members.Count; i++)
                {
                    var member = polygons[members[i]];
                    // Neighbors were already checked against the seed plane when added.
                    if (member.Edges.Count != member.Points.Length) valid = false;

                    foreach (Hare.Geometry.Edge geometry in member.Edges)
                    {
                        if (!member.Points.Contains(geometry.a) || !member.Points.Contains(geometry.b)) valid = false;
                        int incident = 0;
                        Vector tangent = null;
                        for (int j = 0; j < geometry.Polys.Count; j++)
                        {
                            var neighbor = geometry.Polys[j];
                            int id = neighbor.Poly_ID;
                            if (scene.IsTransmissive[id]) continue;
                            if (components[id] != seed)
                            {
                                if (Math.Abs(Hare_math.Dot(normal, neighbor.Normal)) < 1 - planeTolerance ||
                                    neighbor.Points.Any(point => Math.Abs(Hare_math.Dot(point - origin, normal)) > planeTolerance))
                                    continue;
                                if (components[id] >= 0)
                                {
                                    valid = false;
                                    continue;
                                }
                                components[id] = seed;
                                members.Add(id);
                            }

                            incident++;
                            if (tangent == null) tangent = geometry.Tangents[j];
                            else if (Hare_math.Dot(tangent, geometry.Tangents[j]) > -1 + planeTolerance) valid = false;
                        }

                        if (incident == 2) continue;
                        if (incident != 1)
                        {
                            valid = false;
                            continue;
                        }
                        // Hare supplies the adjacency. Only a boundary edge needs classification
                        // here if it was not kept in the scene's diffraction edge lookup.
                        if (!edgeLookup.TryGetValue(geometry, out ScreenEdge edge))
                        {
                            edge = PrepareScreenEdge(scene, geometry, faces, true);
                            if (edge?.Across != null) edgeLookup.Add(geometry, edge);
                        }
                        if (edge?.Across == null)
                        {
                            valid = false;
                            continue;
                        }
                        boundary.Add(edge);
                        degree.TryGetValue(geometry.a.index, out int a);
                        degree[geometry.a.index] = a + 1;
                        degree.TryGetValue(geometry.b.index, out int b);
                        degree[geometry.b.index] = b + 1;
                    }
                }

                // A perimeter may contain several closed loops, including openings.
                if (!valid || boundary.Count < 3 || degree.Values.Any(count => count != 2)) continue;
                var perimeter = new ScreenPerimeter { Origin = origin, Normal = normal, Edges = boundary.ToArray() };
                foreach (int id in members) perimeters[id] = perimeter;
            }
            return perimeters;
        }

        private static ScreenProfiles PrepareScreenProfiles(Polygon_Scene scene, ScreenPerimeter[] perimeters, ScreenEdge[] edges)
        {
            var objectEdges = new Dictionary<int, List<ScreenEdge>>();
            foreach (ScreenEdge edge in edges)
            {
                foreach (var polygon in edge.Geometry.Polys)
                {
                    if (scene.IsTransmissive[polygon.Poly_ID]) continue;
                    int id = scene.ObjectID(polygon.Poly_ID);
                    if (!objectEdges.TryGetValue(id, out var list)) objectEdges.Add(id, list = new List<ScreenEdge>());
                    if (list.Count == 0 || list[list.Count - 1] != edge) list.Add(edge);
                }
            }
            return new ScreenProfiles { Scene = scene, Perimeters = perimeters, ObjectEdges = objectEdges };
        }

        private bool TryScreenProfile(Point source, Point receiver, Vector alongAxis, Vector direction, Vector planeNormal,
            double alongLength, int blocker, ScreenSearch search, ref Point[] path, ref double distance)
        {
            const double tolerance = 1E-8;
            var points = search.ProfilePoints;
            var drape = search.Drape;
            var obstacles = search.ProfileObstacles;
            points.Clear();
            obstacles.Clear();
            Random rnd = search.RayIds;

            void AddPoint(ScreenEdge edge, Point point)
            {
                Vector delta = point - source;
                double along = Hare_math.Dot(delta, alongAxis);
                double offset = Hare_math.Dot(delta, direction);
                if (along > tolerance && along < alongLength - tolerance && offset > tolerance)
                    points.Add((edge, point, along, offset));
            }

            while (blocker >= 0)
            {
                var profiles = search.Profiles;
                if (blocker >= profiles.Perimeters.Length) return false;
                IReadOnlyList<ScreenEdge> edges = profiles.Perimeters[blocker]?.Edges;
                if (edges == null)
                {
                    if (!profiles.ObjectEdges.TryGetValue(profiles.Scene.ObjectID(blocker), out var objectEdges)) return false;
                    edges = objectEdges;
                }
                if (!obstacles.Add(edges)) return false;

                int previousCount = points.Count;
                foreach (ScreenEdge edge in edges)
                {
                    if (!edge.CanDiffract) continue;
                    Point a = edge.Geometry.a, b = edge.Geometry.b;
                    double sideA = Hare_math.Dot(a - source, planeNormal);
                    double sideB = Hare_math.Dot(b - source, planeNormal);
                    bool onA = Math.Abs(sideA) <= tolerance, onB = Math.Abs(sideB) <= tolerance;
                    if (onA) AddPoint(edge, a);
                    if (onB) AddPoint(edge, b);
                    if (!onA && !onB && (sideA > 0) != (sideB > 0))
                        AddPoint(edge, a + (b - a) * (sideA / (sideA - sideB)));
                }
                if (points.Count == previousCount) return false;

                points.Sort((a, b) =>
                {
                    int along = a.Along.CompareTo(b.Along);
                    return along != 0 ? along : b.Offset.CompareTo(a.Offset);
                });
                drape.Clear();
                drape.Add((null, source, 0, 0));
                foreach (var point in points) AddScreenDrapePoint(drape, point);
                AddScreenDrapePoint(drape, (null, receiver, alongLength, 0));

                double length = 0;
                for (int i = 1; i < drape.Count; i++) length += (drape[i].Point - drape[i - 1].Point).Length();
                if (drape.Count <= 2 || length >= distance) return false;

                blocker = -1;
                for (int i = 1; i < drape.Count; i++)
                    if (OcclusionCheck(drape[i - 1].Point, drape[i].Point, 0, ref rnd, out blocker)) break;
                if (blocker >= 0) continue;

                for (int i = 1; i < drape.Count - 1; i++)
                {
                    var bend = drape[i];
                    Point before = drape[i - 1].Point, after = drape[i + 1].Point;
                    if (bend.Edge.AllowsBend(before, after, out double start, out double sweep) &&
                        ScreenBendIsOpen(bend.Edge, bend.Point, start, sweep, ref rnd)) continue;

                    // A plane can pass through a shared vertex. Another incident edge
                    // at the same point may provide the opening for this bend.
                    bool open = false;
                    foreach (var candidate in points)
                    {
                        if (candidate.Edge == bend.Edge || Math.Abs(candidate.Along - bend.Along) > tolerance ||
                            Math.Abs(candidate.Offset - bend.Offset) > tolerance) continue;
                        if (!candidate.Edge.AllowsBend(before, after, out start, out sweep) ||
                            !ScreenBendIsOpen(candidate.Edge, bend.Point, start, sweep, ref rnd)) continue;
                        drape[i] = (candidate.Edge, bend.Point, bend.Along, bend.Offset);
                        open = true;
                        break;
                    }
                    if (!open) return false;
                }

                path = drape.Select(point => point.Point).ToArray();
                distance = length;
                return true;
            }
            return false;
        }

        private static void AddScreenDrapePoint(List<(ScreenEdge Edge, Point Point, double Along, double Offset)> drape,
            (ScreenEdge Edge, Point Point, double Along, double Offset) point)
        {
            if (drape[drape.Count - 1].Along == point.Along) return;
            while (drape.Count > 1)
            {
                var previous = drape[drape.Count - 2];
                var last = drape[drape.Count - 1];
                if ((last.Offset - previous.Offset) * (point.Along - last.Along) >
                    (point.Offset - last.Offset) * (last.Along - previous.Along)) break;
                drape.RemoveAt(drape.Count - 1);
            }
            drape.Add(point);
        }

        private double[] ScreenDrapeTransmission<T>(IReadOnlyList<T> route, Func<T, ScreenEdge> getEdge)
        {
            double[] transmission = Enumerable.Repeat(1.0, BandCount).ToArray();
            for (int k = 1; k < route.Count - 1; k++)
            {
                double[] edgeTransmission = getEdge(route[k]).Transmission;
                if (edgeTransmission != null)
                    for (int oct = 0; oct < BandCount; oct++) transmission[oct] *= edgeTransmission[oct];
            }
            return transmission;
        }

        private bool TryScreenPerimeter(ScreenPerimeter perimeter, Point source, Point receiver, ScreenSearch search,
            ref Point[] path, ref double distance, out double[] transmission)
        {
            const int maxCandidates = ScreenSearch.MaxFaceCandidates, stride = ScreenSearch.FaceRouteStride;
            const double tolerance = 1E-8;
            double unresolved = double.PositiveInfinity;
            var queue = search.FaceCandidates;
            // Each dequeued candidate can create one route. Keep the parent rows available
            // until the search ends, since other queued candidates can still use them.
            var routes = search.FaceRoutes ??= new (ScreenEdge Edge, Point Point)[(maxCandidates + 1) * stride];
            int nextRoute = stride;
            Random rnd = search.RayIds;
            transmission = null;

            void Expand(ScreenPerimeter screen, int route, int count, int leg, double length)
            {
                if (screen == null || count - 2 >= ScreenSearch.MaxFaceBends)
                {
                    unresolved = Math.Min(unresolved, length);
                    return;
                }

                Point from = routes[route + leg - 1].Point, to = routes[route + leg].Point;
                double fromSide = Hare_math.Dot(from - screen.Origin, screen.Normal);
                double toSide = Hare_math.Dot(to - screen.Origin, screen.Normal);
                if (Math.Abs(fromSide) <= tolerance || Math.Abs(toSide) <= tolerance ||
                    (fromSide > 0) == (toSide > 0))
                {
                    unresolved = Math.Min(unresolved, length);
                    return;
                }

                double legLength = Hare_math.distance(from.x, from.y, from.z, to.x, to.y, to.z);
                foreach (ScreenEdge edge in screen.Edges)
                {
                    if (!edge.CanDiffract) continue;
                    Point point = ShortestScreenPathPoint(from, to, edge);
                    double first = Hare_math.distance(from.x, from.y, from.z, point.x, point.y, point.z);
                    double second = Hare_math.distance(point.x, point.y, point.z, to.x, to.y, to.z);
                    // Inserting a bend cannot shorten the route while its existing bends are fixed.
                    double detour = Math.Max(length, length - legLength + first + second);
                    bool repeatsEdge = false;
                    for (int i = 1; i < count - 1 && !repeatsEdge; i++) repeatsEdge = routes[route + i].Edge == edge;
                    if (first <= tolerance || second <= tolerance || repeatsEdge || queue.Count >= maxCandidates)
                    {
                        unresolved = Math.Min(unresolved, detour);
                        continue;
                    }
                    queue.Enqueue((route, count, leg, edge, point), detour);
                }
            }

            routes[0] = (null, source);
            routes[1] = (null, receiver);
            try
            {
                Expand(perimeter, 0, 2, 1, distance);
                for (int tries = 0; tries < maxCandidates && queue.TryDequeue(out var candidate, out double length); tries++)
                {
                    int route = nextRoute, count = candidate.Count + 1;
                    nextRoute += stride;
                    Array.Copy(routes, candidate.Route, routes, route, candidate.Leg);
                    routes[route + candidate.Leg] = (candidate.Edge, candidate.Point);
                    Array.Copy(routes, candidate.Route + candidate.Leg, routes, route + candidate.Leg + 1, candidate.Count - candidate.Leg);

                    // The parent route already cleared the legs before this insertion.
                    int leg = candidate.Leg;
                    for (; leg < count; leg++)
                    {
                        if (!OcclusionCheck(routes[route + leg - 1].Point, routes[route + leg].Point, 0, ref rnd, out int blocker)) continue;
                        Expand(search.FacePerimeters[blocker], route, count, leg, length);
                        break;
                    }
                    if (leg < count) continue;

                    bool open = true;
                    for (int i = 1; i < count - 1 && open; i++)
                    {
                        var bend = routes[route + i];
                        if (!bend.Edge.AllowsBend(routes[route + i - 1].Point, routes[route + i + 1].Point, out double start, out double sweep))
                        {
                            // A new detour can make an earlier bend unnecessary.
                            unresolved = Math.Min(unresolved, length);
                            open = false;
                        }
                        else open = ScreenBendIsOpen(bend.Edge, bend.Point, start, sweep, ref rnd);
                    }
                    if (!open) continue;

                    path = new Point[count];
                    distance = 0;
                    for (int i = 0; i < count; i++)
                    {
                        path[i] = routes[route + i].Point;
                        if (i > 0) distance += (path[i] - path[i - 1]).Length();
                    }
                    if (count > 3)
                        transmission = ScreenDrapeTransmission(new ArraySegment<(ScreenEdge Edge, Point Point)>(routes, route, count), bend => bend.Edge);
                    return unresolved >= length;
                }
                return false;
            }
            finally
            {
                queue.Clear();
                Array.Clear(routes, 0, nextRoute);
            }
        }

        /// <summary>
        /// Adds Screen attenuation to this calculation (for individual point elements).
        /// </summary>
        private double[] Process_Screen_Attenuation(Point SrcPt, int rec_id, ScreenEdge[] edges, ScreenSearch search,
            ref Point[] path, ref double dist, ScreenPerimeter perimeter = null, int blocker = -1)
        {
            Point receiver = Receiver[rec_id];
            Vector dir = receiver - SrcPt;
            double directLength = dir.Length();
            double[] screenAtten = search.Attenuation;
            path = null;
            dist = directLength;
            if (directLength == 0 || edges.Length == 0)
            {
                Array.Clear(screenAtten, 0, screenAtten.Length);
                return screenAtten;
            }

            if (search.Profiles != null)
            {
                dir /= directLength;
                double horizontal = Math.Sqrt(dir.dx * dir.dx + dir.dy * dir.dy);
                bool hasBearing = horizontal > 1E-8;
                Vector alongAxis = hasBearing ? new Vector(dir.dx / horizontal, dir.dy / horizontal, 0) : dir;
                double alongLength = hasBearing ? directLength * horizontal : directLength;
                Vector left = hasBearing ? new Vector(-alongAxis.dy, alongAxis.dx, 0) : new Vector(0, 1, 0);
                Vector up = Hare_math.Cross(dir, left);
                double length = double.PositiveInfinity;
                double[] profileTransmission = null;
                if (hasBearing &&
                    TryScreenProfile(SrcPt, receiver, alongAxis, up, left, alongLength, blocker, search, ref path, ref length))
                    profileTransmission = search.Drape.Count > 3 ? ScreenDrapeTransmission(search.Drape, bend => bend.Edge) : null;
                if (TryScreenProfile(SrcPt, receiver, alongAxis, left, up, alongLength, blocker, search, ref path, ref length))
                    profileTransmission = search.Drape.Count > 3 ? ScreenDrapeTransmission(search.Drape, bend => bend.Edge) : null;
                if (TryScreenProfile(SrcPt, receiver, alongAxis, left * -1, up, alongLength, blocker, search, ref path, ref length))
                    profileTransmission = search.Drape.Count > 3 ? ScreenDrapeTransmission(search.Drape, bend => bend.Edge) : null;

                if (path != null)
                {
                    dist = length;
                    return ScreenAttenuation(length - directLength, search, profileTransmission);
                }
                Array.Clear(screenAtten, 0, screenAtten.Length);
                return screenAtten;
            }

            double[] transmission = null;
            if (perimeter != null && TryScreenPerimeter(perimeter, SrcPt, receiver, search, ref path, ref dist, out transmission))
                return ScreenAttenuation(dist - directLength, search, transmission);

            double DetourLength(Point point) =>
                Hare_math.distance(SrcPt.x, SrcPt.y, SrcPt.z, point.x, point.y, point.z) +
                Hare_math.distance(point.x, point.y, point.z, receiver.x, receiver.y, receiver.z);

            var edgePoints = search.EdgePoints;
            var queue = search.Queue;
            edgePoints.Clear();
            queue.Clear();
            double upperBound = path == null ? double.PositiveInfinity : dist;
            IEnumerable<((ScreenEdge Edge, Point Point, double Start, double Sweep, bool Minimum) Element, double Priority)> Candidates()
            {
                foreach (ScreenEdge edge in edges)
                {
                    Point point = ShortestScreenPathPoint(SrcPt, receiver, edge);
                    double lowerBound = DetourLength(point);
                    if (lowerBound >= upperBound) continue;
                    edgePoints.Add((edge, point, lowerBound));
                    if (edge.AllowsBend(SrcPt, receiver, out double start, out double sweep))
                        yield return ((edge, point, start, sweep, true), lowerBound);
                }
            }

            Random rnd = search.RayIds;
            queue.EnqueueRange(Candidates());
            while (queue.TryDequeue(out var candidate, out double length))
            {
                if (path != null && length >= dist) break;
                Point point = candidate.Point;
                if (ScreenPathIsClear(candidate.Edge, SrcPt, point, receiver, candidate.Start, candidate.Sweep, ref rnd))
                {
                    path = new Point[3] { SrcPt, point, receiver };
                    dist = length;
                    transmission = null;
                    break;
                }

                if (!candidate.Minimum) continue;
                // A partial obstruction can hide the minimum while leaving the edge usable.
                for (int i = 0; i < 2; i++)
                {
                    Point end = i == 0 ? candidate.Edge.Geometry.a : candidate.Edge.Geometry.b;
                    if (Hare_math.distance(end.x, end.y, end.z, point.x, point.y, point.z) <= 1E-9) continue;
                    Point middle = (end + point) / 2;
                    queue.Enqueue((candidate.Edge, middle, candidate.Start, candidate.Sweep, false), DetourLength(middle));
                    queue.Enqueue((candidate.Edge, end, candidate.Start, candidate.Sweep, false), DetourLength(end));
                }
            }

            if (path == null || edgePoints.Count > 1)
            {
                // Any route using an edge is at least as long as its best single-bend detour.
                // Use the clear path as an upper bound before building similarly directed drapes.
                int minimumBends = path == null ? 1 : 2;
                double bestLength = path == null ? double.PositiveInfinity : dist;
                dir /= directLength;
                var remaining = search.DrapingEdges;
                remaining.Clear();
                foreach (var candidate in edgePoints)
                {
                    if (candidate.LowerBound >= bestLength) continue;
                    Vector offset = candidate.Point - SrcPt;
                    double along = Hare_math.Dot(offset, dir);
                    if (along <= 0 || along >= directLength) continue;

                    Vector normal = Hare_math.Cross(dir, offset);
                    double height = normal.Length();
                    if (height == 0) continue;
                    remaining.Add((candidate.Edge, candidate.Point, normal / height, along, height));
                }

                while (remaining.Count >= minimumBends)
                {
                    Vector normal = remaining[0].Normal;
                    var cluster = remaining.Where(edge => Hare_math.Dot(normal, edge.Normal) > 0.8)
                        .OrderBy(edge => edge.Along).ThenByDescending(edge => edge.Offset).ToList();
                    remaining.RemoveAll(edge => Hare_math.Dot(normal, edge.Normal) > 0.8);

                    // The upper convex envelope of the projected edges is the taut path
                    // in this profile. Keep the actual 3D points for visibility and length.
                    cluster.Add((null, receiver, null, directLength, 0));
                    var drape = search.Drape;
                    drape.Clear();
                    drape.Add((null, SrcPt, 0, 0));
                    foreach (var edge in cluster) AddScreenDrapePoint(drape, (edge.Edge, edge.Point, edge.Along, edge.Offset));
                    if (drape.Count < minimumBends + 2) continue;

                    double length = 0;
                    for (int k = 1; k < drape.Count; k++) length += (drape[k].Point - drape[k - 1].Point).Length();
                    if (path != null && length >= dist) continue;

                    bool clear = true;
                    for (int k = 1; k < drape.Count && clear; k++)
                    {
                        clear = !OcclusionCheck(drape[k - 1].Point, drape[k].Point, 0, ref rnd, out _);
                        if (clear && k < drape.Count - 1)
                        {
                            ScreenEdge edge = drape[k].Edge;
                            clear = edge.AllowsBend(drape[k - 1].Point, drape[k + 1].Point, out double start, out double sweep) &&
                                ScreenBendIsOpen(edge, drape[k].Point, start, sweep, ref rnd);
                        }
                    }
                    if (!clear) continue;

                    path = drape.Select(edge => edge.Point).ToArray();
                    dist = length;
                    transmission = ScreenDrapeTransmission(drape, bend => bend.Edge);
                }
            }

            queue.Clear();
            edgePoints.Clear();
            search.DrapingEdges.Clear();
            search.Drape.Clear();
            if (path == null)
            {
                Array.Clear(screenAtten, 0, screenAtten.Length);
                return screenAtten;
            }
            return ScreenAttenuation(dist - directLength, search, transmission);
        }

        private double[] ScreenAttenuation(double excess, ScreenSearch search, double[] transmission)
        {
            double[] screenAtten = search.Attenuation;
            double scale = 4 * Math.PI * Math.Max(0, excess) / C_Sound;
            double n = Math.Sqrt(31.5 * scale);
            double[] thirdOctaveFrequencies = search.ThirdOctaveFrequencies;
            double grazingPower = 1 / Math.Sqrt(10);
            for (int oct = 0; oct < BandCount; oct++)
            {
                n = thirdOctaveFrequencies == null ? n * Math.Sqrt(2) : Math.Sqrt(scale * thirdOctaveFrequencies[oct]);
                // Kurze and Anderson (1971), doi:10.1016/0003-682X(71)90024-7.
                // Convert the 20 log pressure term to linear power, including the 5 dB grazing loss.
                double pressureRatio = n == 0 ? 1 : Math.Tanh(n) / n;
                screenAtten[oct] = grazingPower * pressureRatio * pressureRatio;
                if (transmission != null) screenAtten[oct] *= transmission[oct];
            }
            return screenAtten;
        }

        private bool ScreenPathIsClear(ScreenEdge edge, Point source, Point point, Point receiver, double start, double sweep, ref Random rnd)
        {
            return !OcclusionCheck(source, point, 0, ref rnd, out _) && !OcclusionCheck(point, receiver, 0, ref rnd, out _) &&
                ScreenBendIsOpen(edge, point, start, sweep, ref rnd);
        }

        private bool ScreenBendIsOpen(ScreenEdge edge, Point point, double start, double sweep, ref Random rnd)
        {
            if (sweep == 0) return true;

            // A face can touch the edge without sharing its Hare vertices (e.g. an
            // unsplit floor below a screen). Check the local air sector on accepted legs.
            const double radius = 1E-4;
            Point previous = point + radius * (Math.Cos(start) * edge.Across + Math.Sin(start) * edge.Around);
            for (int i = 1; i <= 3; i++)
            {
                double angle = start + sweep * i / 3;
                Point next = point + radius * (Math.Cos(angle) * edge.Across + Math.Sin(angle) * edge.Around);
                if (OcclusionCheck(previous, next, 0, ref rnd, out _)) return false;
                previous = next;
            }
            return true;
        }

        private bool OcclusionCheck(Hare.Geometry.Point Src, Hare.Geometry.Point EndPt, int Thread_Id, ref Random Rnd, out int blocker)
        {
            blocker = -1;
            Hare.Geometry.Vector D = (Src - EndPt);
            double L = D.Length();
            if (L == 0) return false;
            double L2 = 0;
            D.Normalize();
            Ray R = new Ray(EndPt, D, Thread_Id, Rnd.Next());

            Hare.Geometry.X_Event X;
            do
            {
                if (Room.shoot(R, 0, out X) && Room.IsTransmissive[X.Poly_id])
                {
                    ///The ray hit something transparent. Account for this...
                    R.x = X.X_Point.x;
                    R.y = X.X_Point.y;
                    R.z = X.X_Point.z;
                    R.Ray_ID = Rnd.Next();
                    L2 += X.t;
                    continue;
                }
                break;
            } while (true);

            ///If it hits nothing, then there is nothing occluding... IsOccluded = false
            if (!X.Hit) return false;

            ///If the thing it hit is closer than the source, then it is occluded... IsOccluded = true
            L2 += X.t;
            if (L2 < L - 1E-9 * Math.Max(1, L))
            {
                blocker = X.Poly_id;
                return true;
            }

            ///If we got this far, then there is nothing occluding... 
            return false;
        }

        private static Point ShortestScreenPathPoint(Point source, Point receiver, ScreenEdge edge)
        {
            Point a = edge.Geometry.a;
            Vector axis = edge.Axis;
            double sx = source.x - a.x, sy = source.y - a.y, sz = source.z - a.z;
            double rx = receiver.x - a.x, ry = receiver.y - a.y, rz = receiver.z - a.z;
            double us = Hare_math.Dot(sx, sy, sz, axis.dx, axis.dy, axis.dz);
            double ur = Hare_math.Dot(rx, ry, rz, axis.dx, axis.dy, axis.dz);
            Hare_math.Cross(sx, sy, sz, axis.dx, axis.dy, axis.dz, out double scx, out double scy, out double scz);
            Hare_math.Cross(rx, ry, rz, axis.dx, axis.dy, axis.dz, out double rcx, out double rcy, out double rcz);
            double rs = Math.Sqrt(scx * scx + scy * scy + scz * scz);
            double rr = Math.Sqrt(rcx * rcx + rcy * rcy + rcz * rcz);
            // Unfold the two perpendicular distances on opposite sides of the edge.
            double u = rs + rr == 0 ? (us + ur) / 2 : us + (ur - us) * (rs / (rs + rr));
            if (u <= 0) return a;
            if (u >= edge.Length) return edge.Geometry.b;
            return new Point(a.x + axis.dx * u, a.y + axis.dy * u, a.z + axis.dz * u);
        }

        /// <summary>
        /// Called by Pach_RunSim_Command. Indicates whether or not the simulation has completed.
        /// </summary>
        /// <returns>Returns running if any threads in this simulation are still running. Returns stopped if all have stopped.</returns>
        public override System.Threading.ThreadState ThreadState()
        {
            if (T.ThreadState == System.Threading.ThreadState.Running || T.ThreadState == System.Threading.ThreadState.WaitSleepJoin) return System.Threading.ThreadState.Running;
            return System.Threading.ThreadState.Stopped;
        }

        /// <summary>
        /// Consolidates output from all threads into a single set of output. 
        /// </summary>
        public override void Combine_ThreadLocal_Results()
        {
        }

        /// <summary>
        /// Checks whether the direct sound meets the receiver (true) or if it is obstructed (false).
        /// </summary>
        /// <param name="rec_id">Index of the receiver.</param>
        /// <param name="rnd">Random number, used to instantiate a ray.</param>
        private void Check_Validity(int rec_id, int rnd, Point SrcOrigin, out double[] TransMod, out int blocker)
        {
            Vector d = Receiver[rec_id] - SrcOrigin;
            double dist = d.Length();
            d.Normalize();
            Ray R = new Ray(SrcOrigin, d, 0, rnd);
            double x1 = 0, x2 = 0;
            double t;
            int x3 = 0;
            Point x4;
            blocker = -1;
            TransMod = Enumerable.Repeat(1.0, BandCount).ToArray();
            while (true)
            {
                if (Room.shoot(R, out x1, out x2, out x3, out x4, out t))
                {
                    Validity[rec_id] = (t >= dist);
                    if (!Validity[rec_id] && Room.IsTransmissive[x3]) 
                    {
                        for(int oct = 0; oct < BandCount; oct++) TransMod[oct] *= Room.TransmissionSpectrum(x3, ThirdOctave)[oct];
                        R.x = x4.x;
                        R.y = x4.y;
                        R.z = x4.z;
                        continue;
                    }
                    if (!Validity[rec_id]) blocker = x3;
                    break;
                }
                else
                {
                    Validity[rec_id] = true;
                    break;
                }
            }
        }

        /// <summary>
        /// Called by each thread from the begin method.
        /// </summary>
        public void Calculate()
        {
            System.Threading.Volatile.Write(ref current_Receiver, 0);
            if (Src is SurfaceSource)
            {
                Surface_Calculation();
            }
            else
            {
                Polygon_Scene screenScene = Room as Polygon_Scene;
                var edgeLookup = Screen_atten && (ScreenPerimeterLookup || ScreenThreeDirections) && screenScene != null
                    ? new Dictionary<Hare.Geometry.Edge, ScreenEdge>()
                    : null;
                ScreenEdge[] screenEdges = Screen_atten ? PrepareScreenEdges(screenScene, edgeLookup) : Array.Empty<ScreenEdge>();
                ScreenPerimeter[] screenPerimeters = edgeLookup == null ? null : PrepareScreenPerimeters(screenScene, edgeLookup);
                edgeLookup = null;
                ScreenProfiles screenProfiles = ScreenThreeDirections && screenPerimeters != null
                    ? PrepareScreenProfiles(screenScene, screenPerimeters, screenEdges)
                    : null;
                using var screenSearch = Screen_atten
                    ? new System.Threading.ThreadLocal<ScreenSearch>(() => new ScreenSearch(BandCount, ThirdOctave, screenProfiles,
                        ScreenPerimeterLookup ? screenPerimeters : null))
                    : null;
                // Point source or cluster source
                List<Environment.Source> srcs = Src.Type() == "Cluster" ? (Src as SourceCluster).Sources : new List<Environment.Source> { Src };
                bool coherent = Src is SourceCluster cluster && cluster.CoherentSpeakers;
                SpeakerArrivals = coherent ? new List<SpeakerArrival>[Receiver.Count] : null;
                int processors = System.Environment.ProcessorCount;
                int receiverWorkers = Math.Min(processors, Receiver.Count);
                bool shareWorkers = mappingReceiver && ScreenPerimeterLookup && screenEdges.Length > 0 &&
                    processors > 1 && receiverWorkers > 0 && srcs.Any(source => source is LineSource);
                using var spareScreenWorkers = shareWorkers
                    ? new System.Threading.SemaphoreSlim(processors - receiverWorkers, processors)
                    : null;
                int workersPerReceiver = processors / Math.Max(1, Receiver.Count);
                ParallelOptions lineScreenParallelism = !shareWorkers && mappingReceiver && screenEdges.Length > 0 && workersPerReceiver > 1
                    ? new ParallelOptions { MaxDegreeOfParallelism = workersPerReceiver }
                    : null;

                // Initialize main storage
                Validity = new bool[Receiver.Count];
                Io = new double[Receiver.Count][][];
                Time_Pt = new double[Receiver.Count];
                Dir_Rec_Pos = new float[Receiver.Count][,,];
                Dir_Rec_Neg = new float[Receiver.Count][,,];

                void Calculate_Receiver(int i)
                {
                    Random i_rnd = new Random(i * 1000 + 1);
                    Rho_C[i] = Room.Rho_C(Receiver[i]);
                    if (coherent) SpeakerArrivals[i] = new List<SpeakerArrival>();
                    bool anyVisible = false;

                    // 1. First pass: Determine bounds (min/max time) for ALL sources to size array once
                    double min_dist_all = double.PositiveInfinity;
                    double max_dist_all = double.NegativeInfinity;

                    foreach (var s in srcs)
                    {
                        if (s is LineSource ls)
                        {
                            // Calculate distance to Bounding Box of the Line Source
                            double dx = Math.Max(Math.Max(ls.bounds.Min_PT.x - Receiver[i].x, 0), Receiver[i].x - ls.bounds.Max_PT.x);
                            double dy = Math.Max(Math.Max(ls.bounds.Min_PT.y - Receiver[i].y, 0), Receiver[i].y - ls.bounds.Max_PT.y);
                            double dz = Math.Max(Math.Max(ls.bounds.Min_PT.z - Receiver[i].z, 0), Receiver[i].z - ls.bounds.Max_PT.z);
                            double d_min_box = Math.Sqrt(dx * dx + dy * dy + dz * dz);

                            dx = Math.Max(Math.Abs(Receiver[i].x - ls.bounds.Min_PT.x), Math.Abs(Receiver[i].x - ls.bounds.Max_PT.x));
                            dy = Math.Max(Math.Abs(Receiver[i].y - ls.bounds.Min_PT.y), Math.Abs(Receiver[i].y - ls.bounds.Max_PT.y));
                            dz = Math.Max(Math.Abs(Receiver[i].z - ls.bounds.Min_PT.z), Math.Abs(Receiver[i].z - ls.bounds.Max_PT.z));
                            double d_max_box = Math.Sqrt(dx * dx + dy * dy + dz * dz);

                            double min_dist = mappingReceiver ? (Receiver[i] - ls.ClosestPoint(Receiver[i], out _, out _)).Length() : d_min_box;
                            if (min_dist < min_dist_all) min_dist_all = min_dist;
                            if (d_max_box > max_dist_all) max_dist_all = d_max_box;
                        }
                        else
                        {
                            // Point Source
                            double d = (Receiver[i] - s.Origin).Length();
                            double minimumDelay = coherent && s.IsSpeaker && s.SpeakerDelaySeconds != null ? s.SpeakerDelaySeconds.Min() : 0;
                            double maximumDelay = coherent && s.IsSpeaker && s.SpeakerDelaySeconds != null ? s.SpeakerDelaySeconds.Max() : 0;
                            if (d + minimumDelay * C_Sound < min_dist_all) min_dist_all = d + minimumDelay * C_Sound;
                            if (d + maximumDelay * C_Sound > max_dist_all) max_dist_all = d + maximumDelay * C_Sound;
                        }
                    }  

                    if (double.IsInfinity(min_dist_all)) { min_dist_all = 0; max_dist_all = 100; }

                    // Setup Buffers
                    Time_Pt[i] = min_dist_all / C_Sound + Delay_ms;
                    int samples = SPL_Only ? 1 : Math.Max((int)Math.Ceiling((max_dist_all - min_dist_all) * SampleFreq / C_Sound) + 100, 1);

                    Io[i] = new double[BandCount][];
                    Dir_Rec_Pos[i] = new float[BandCount, samples, 3];
                    Dir_Rec_Neg[i] = new float[BandCount, samples, 3];

                    for (int oct = 0; oct < BandCount; oct++)
                    {
                        Io[i][oct] = new double[samples];
                    }

                    // 2. Iterate Sources and Compute Energy
                    for (int sourceIndex = 0; sourceIndex < srcs.Count; sourceIndex++)
                    {
                        var s = srcs[sourceIndex];
                        if (s is LineSource ls)
                        {
                            Line_Calculation(ls, i, i_rnd, screenEdges, screenPerimeters, screenSearch, lineScreenParallelism, spareScreenWorkers);
                            anyVisible |= Validity[i];
                        }
                        else
                        {
                            // Point Source Logic
                            double[] transmod;
                            Check_Validity(i, i_rnd.Next(), s.Origin, out transmod, out int blocker);
                            anyVisible |= Validity[i];
                            bool coherentSpeaker = coherent && s.IsSpeaker;

                            Vector dir = Receiver[i] - s.Origin;
                            double Length = dir.Length();
                            dir /= Length;
                            double[] Power = s.DirPower(0, i_rnd.Next(), dir);

                            double[] arrivalEnergy = new double[BandCount];
                            double arrivalTime = Length / C_Sound;
                            int t = 0;

                            if (!Validity[i] && Screen_atten)
                            {
                                Point[] path = null;
                                double dist = 0;
                                ScreenPerimeter perimeter = blocker < 0 ? null : screenPerimeters?[blocker];
                                double[] Atten = Process_Screen_Attenuation(s.Origin, i, screenEdges, screenSearch.Value, ref path, ref dist, perimeter, blocker);
                                if (path == null) continue;
                                arrivalTime = dist / C_Sound;

                                t = SPL_Only ? 0 : (int)Math.Floor((dist / C_Sound - Time_Pt[i]) * SampleFreq);

                                if (t >= Io[i][0].Length)
                                {
                                    int newLen = t + 50;
                                    for (int oct = 0; oct < BandCount; oct++)
                                    {
                                        Array.Resize(ref Io[i][oct], newLen);
                                        //Array.Resize(ref Dir_Rec_Pos, newLen);
                                        //Array.Resize(ref Dir_Rec_Neg, newLen);
                                    }
                                    float[,,] positive = new float[BandCount, newLen, 3], negative = new float[BandCount, newLen, 3];
                                    for (int band = 0; band < BandCount; band++) for (int time = 0; time < Dir_Rec_Pos[i].GetLength(1); time++) for (int axis = 0; axis < 3; axis++)
                                    {
                                        positive[band, time, axis] = Dir_Rec_Pos[i][band, time, axis];
                                        negative[band, time, axis] = Dir_Rec_Neg[i][band, time, axis];
                                    }
                                    Dir_Rec_Pos[i] = positive; Dir_Rec_Neg[i] = negative;
                                }
                                else if (t < 0) t = 0;

                                for (int oct = 0; oct < BandCount; oct++)
                                {
                                    arrivalEnergy[oct] = Power[oct] * Atten[oct] * transmod[oct] * Math.Pow(10, -.1 * Room.Attenuation(0, ThirdOctave)[oct] * dist) / (4 * Math.PI * dist * dist);
                                }

                                Room.AttenuatePath(arrivalEnergy, path);
                                Vector edgeDir = path[path.Length - 1] - path[path.Length - 2];
                                if (edgeDir.Length() > 0) dir = edgeDir;
                                dir.Normalize();
                            }
                            else
                            {
                                // Direct Path (Unobstructed or Screen Off)
                                t = SPL_Only ? 0 : (int)Math.Floor((Length / C_Sound - Time_Pt[i]) * SampleFreq);
                                if (t < 0) t = 0;
                                if (t >= Io[i][0].Length) t = Io[i][0].Length - 1;

                                for (int oct = 0; oct < BandCount; oct++)
                                {
                                    arrivalEnergy[oct] = Power[oct] * Math.Pow(10, -.1 * Room.Attenuation(0, ThirdOctave)[oct] * Length) * transmod[oct] / (4 * Math.PI * Length * Length);
                                }
                            }

                            if (Validity[i] || !Screen_atten) Room.AttenuatePath(arrivalEnergy, s.Origin, Receiver[i]);
                            if (!coherentSpeaker) for (int band = 0; band < BandCount; band++) Io[i][band][t] += arrivalEnergy[band];

                            if (this.SPL_Only) t = 0;
                            if (coherentSpeaker)
                            {
                                double minimum = s.SpeakerDelaySeconds == null ? 0 : s.SpeakerDelaySeconds.Min();
                                SpeakerArrivals[i].Add(new SpeakerArrival
                                {
                                    SourceIndex = sourceIndex,
                                    Time = arrivalTime + minimum,
                                    Pressure = arrivalEnergy.Select((energy, band) => Oct_choice.Contains(band) ? Math.Sqrt(Math.Max(0, energy) * Rho_C[i]) : 0).ToArray(),
                                    Delays = s.SpeakerDelaySeconds == null ? new double[] { 0 } : s.SpeakerDelaySeconds.Select(delay => delay - minimum).ToArray(),
                                    Direction = new Vector(-dir.dx, -dir.dy, -dir.dz)
                                });
                                continue;
                            }
                            
                            // Accumulate Directions
                            for (int oct = 0; oct < BandCount; oct++)
                            {
                                Vector V = dir * Io[i][oct][t];
                                if (-V.dx > 0) Dir_Rec_Pos[i][oct, t, 0] -= (float)V.dx; else Dir_Rec_Neg[i][oct, t, 0] -= (float)V.dx;
                                if (-V.dy > 0) Dir_Rec_Pos[i][oct, t, 1] -= (float)V.dy; else Dir_Rec_Neg[i][oct, t, 1] -= (float)V.dy;
                                if (-V.dz > 0) Dir_Rec_Pos[i][oct, t, 2] -= (float)V.dz; else Dir_Rec_Neg[i][oct, t, 2] -= (float)V.dz;
                            }
                        }
                    }
                    if (mappingReceiver || coherent)
                        Validity[i] = anyVisible || (coherent && SpeakerArrivals[i].Any(arrival => arrival.Pressure.Any(value => value > 0)));
                    System.Threading.Interlocked.Increment(ref current_Receiver);
                }

                if (spareScreenWorkers == null) Parallel.For(0, Receiver.Count, Calculate_Receiver);
                else
                {
                    int nextReceiver = -1;
                    Parallel.For(0, receiverWorkers, (_, state) =>
                    {
                        try
                        {
                            while (!state.IsExceptional)
                            {
                                int receiver = System.Threading.Interlocked.Increment(ref nextReceiver);
                                if (receiver >= Receiver.Count) break;
                                Calculate_Receiver(receiver);
                            }
                        }
                        finally
                        {
                            // Return this worker's reserved slot when there are no more receivers to claim.
                            spareScreenWorkers.Release();
                        }
                    });
                }
            }

            for (int rec = 0; rec < Io.Length; rec++)
                for (int band = 0; band < BandCount; band++)
                    if (!Oct_choice.Contains(band))
                    {
                        Array.Clear(Io[rec][band], 0, Io[rec][band].Length);
                        for (int time = 0; time < Dir_Rec_Pos[rec].GetLength(1); time++)
                            for (int axis = 0; axis < 3; axis++)
                            {
                                Dir_Rec_Pos[rec][band, time, axis] = 0;
                                Dir_Rec_Neg[rec][band, time, axis] = 0;
                            }
                    }
            // Coherent speaker energy is obtained from the summed pressure response.
            // Populate it before callers consume Io (mapping does not create filters).
            if (CoherentSpeakers) Create_Filter(!mappingReceiver);
        }

        public double[] Dir_Filter(int Rec_ID, double alt, double azi, bool degrees, int Sampling_Frequency, bool flat)
        {
            if (Sampling_Frequency == 44100 && flat && Fdir == null) Create_Filter();
            double[][] F_dir_temp = (Sampling_Frequency == 44100 && flat) ? Fdir[Rec_ID] : Create_Filter(SWL, Rec_ID, Sampling_Frequency);
            bool cachedDirectional = Sampling_Frequency == 44100 && flat;
            int dir0 = cachedDirectional ? 0 : 1;
            int filterLength = F_dir_temp[dir0].Length;
            double[] Fn = new double[filterLength];

            if (Dir_Rec_Pos[Rec_ID].GetLength(1) > 1)
            {
                for (int i = 0; i < filterLength; i++)
                {
                    Vector D = new Vector(1,0,0);
                    Vector Vn = Utilities.PachTools.Rotate_Vector(Utilities.PachTools.Rotate_Vector(D, azi, 0, degrees), 0, alt, degrees);
                    Vn.Normalize();
                    Fn[i] = Vn.dx * ((Vn.dx > 0) ? F_dir_temp[dir0][i] : F_dir_temp[dir0 + 1][i]) +
                            Vn.dy * ((Vn.dy > 0) ? F_dir_temp[dir0 + 2][i] : F_dir_temp[dir0 + 3][i]) +
                            Vn.dz * ((Vn.dz > 0) ? F_dir_temp[dir0 + 4][i] : F_dir_temp[dir0 + 5][i]);
                }
            }
            else
            {
                Vector D = new Vector(1, 0, 0);
                Vector Vn = Utilities.PachTools.Rotate_Vector(Utilities.PachTools.Rotate_Vector(D, azi, 0, degrees), 0, alt, degrees);
                Vn.Normalize();
                int limit = Math.Min(16384, filterLength);
                for (int i = 0; i < limit; i++) Fn[i] = Vn.dx * ((Vn.dx > 0) ? F_dir_temp[dir0][i] : F_dir_temp[dir0 + 1][i]) +
                                                            Vn.dy * ((Vn.dy > 0) ? F_dir_temp[dir0 + 2][i] : F_dir_temp[dir0 + 3][i]) +
                                                            Vn.dz * ((Vn.dz > 0) ? F_dir_temp[dir0 + 4][i] : F_dir_temp[dir0 + 5][i]);
            }
            return Fn;
        }

        public double[][] Dir_Filter(int Rec_ID, double alt, double azi, bool degrees, int Sampling_Frequency, bool Figure8, bool flat)
        {
            if (Sampling_Frequency == 44100 && flat && Fdir == null) Create_Filter();
            double[][] F_dir_temp = (Sampling_Frequency == 44100 && flat) ? Fdir[Rec_ID] : Create_Filter(SWL, Rec_ID, Sampling_Frequency);
            bool cachedDirectional = Sampling_Frequency == 44100 && flat;
            int dir0 = cachedDirectional ? 0 : 1;
            int filterLength = F_dir_temp[dir0].Length;
            double[][] Fn = new double[filterLength][];

            if (Figure8)
            {
                for (int i = 0; i < filterLength; i++)
                {
                    Vector Vn = Utilities.PachTools.Rotate_Vector(Utilities.PachTools.Rotate_Vector(new Vector(F_dir_temp[dir0][i] - F_dir_temp[dir0 + 1][i], F_dir_temp[dir0 + 2][i] - F_dir_temp[dir0 + 3][i], F_dir_temp[dir0 + 4][i] - F_dir_temp[dir0 + 5][i]), azi, 0, degrees), 0, alt, degrees);
                    Fn[i] = new double[3] { Vn.dx, Vn.dy, Vn.dz };
                }
            }
            else
            {
                if (Dir_Rec_Pos[Rec_ID].GetLength(1) > 1)
                {
                    for (int i = 0; i < Fn.Length; i++) Fn[i] = new double[3];

                    for (int i = 0; i < filterLength; i++)
                    {
                        double[] Eo = new double[BandCount];
                        Vector D = new Vector(1, 0, 0);
                        Vector Vn = Utilities.PachTools.Rotate_Vector(Utilities.PachTools.Rotate_Vector(D, azi, 0, degrees), 0, alt, degrees);
                        Vn.Normalize();

                        Fn[i][0] += Vn.dx * ((Vn.dx > 0) ? F_dir_temp[dir0][i] : F_dir_temp[dir0 + 1][i]) +
                                    Vn.dy * ((Vn.dy > 0) ? F_dir_temp[dir0 + 2][i] : F_dir_temp[dir0 + 3][i]) +
                                    Vn.dz * ((Vn.dz > 0) ? F_dir_temp[dir0 + 4][i] : F_dir_temp[dir0 + 5][i]);
                        Fn[i][1] += Vn.dy * ((Vn.dx > 0) ? F_dir_temp[dir0][i] : F_dir_temp[dir0 + 1][i]) +
                                    Vn.dx * ((Vn.dy > 0) ? F_dir_temp[dir0 + 2][i] : F_dir_temp[dir0 + 3][i]) +
                                    Vn.dz * ((Vn.dz > 0) ? F_dir_temp[dir0 + 4][i] : F_dir_temp[dir0 + 5][i]);
                        Fn[i][2] += Vn.dz * ((Vn.dx > 0) ? F_dir_temp[dir0][i] : F_dir_temp[dir0 + 1][i]) +
                                    Vn.dy * ((Vn.dy > 0) ? F_dir_temp[dir0 + 2][i] : F_dir_temp[dir0 + 3][i]) +
                                    Vn.dx * ((Vn.dz > 0) ? F_dir_temp[dir0 + 4][i] : F_dir_temp[dir0 + 5][i]);
                    }
                }
                else
                {
                    for (int i = 0; i < Fn.Length; i++) Fn[i] = new double[3];
                    Vector Vp = new Vector(0, 0, 0);
                    Vector Vn = new Vector(0, 0, 0);
                    if (Dir_Rec_Pos[Rec_ID][4,0,0] > -Dir_Rec_Neg[Rec_ID][4,0,0]) { Vp.dx = Dir_Rec_Pos[Rec_ID][4,0,0]; Vn.dx = Dir_Rec_Neg[Rec_ID][4,0,0]; } else { Vp.dx = Dir_Rec_Neg[Rec_ID][4,0,0]; Vn.dx = Dir_Rec_Pos[Rec_ID][4,0,0]; }
                    if (Dir_Rec_Pos[Rec_ID][4,0,1] > -Dir_Rec_Neg[Rec_ID][4,0,1]) { Vp.dy = Dir_Rec_Pos[Rec_ID][4,0,1]; Vn.dy = Dir_Rec_Neg[Rec_ID][4,0,1]; } else { Vp.dy = Dir_Rec_Neg[Rec_ID][4,0,1]; Vn.dy = Dir_Rec_Pos[Rec_ID][4,0,1]; }
                    if (Dir_Rec_Pos[Rec_ID][4,0,2] > -Dir_Rec_Neg[Rec_ID][4,0,2]) { Vp.dz = Dir_Rec_Pos[Rec_ID][4,0,2]; Vn.dz = Dir_Rec_Neg[Rec_ID][4,0,2]; } else { Vp.dz = Dir_Rec_Neg[Rec_ID][4,0,2]; Vn.dz = Dir_Rec_Pos[Rec_ID][4,0,2]; }
                    Vp = Utilities.PachTools.Rotate_Vector(Utilities.PachTools.Rotate_Vector(Vp, azi, 0, degrees), 0, alt, degrees);
                    Vn = Utilities.PachTools.Rotate_Vector(Utilities.PachTools.Rotate_Vector(Vn, azi, 0, degrees), 0, alt, degrees);
                    double VM = Math.Sqrt(Math.Max(Vp.dx * Vp.dx, Vn.dx * Vn.dx) + Math.Max(Vp.dy * Vp.dy, Vn.dy * Vn.dy) + Math.Max(Vp.dz * Vp.dz, Vn.dz * Vn.dz));
                    if (VM > 0)
                    {
                        Vp /= VM;
                        Vn /= VM;
                    }

                    double[] omni = cachedDirectional ? F[Rec_ID] : F_dir_temp[0];
                    int limit = Math.Min(Fn.Length, omni.Length);
                    if (Vp.dx > 0) for (int i = 0; i < limit; i++) Fn[i][0] += omni[i] * Vp.dx;
                    if (Vp.dy > 0) for (int i = 0; i < limit; i++) Fn[i][1] += omni[i] * Vp.dy;
                    if (Vp.dz > 0) for (int i = 0; i < limit; i++) Fn[i][2] += omni[i] * Vp.dz;
                    if (Vn.dx > 0) for (int i = 0; i < limit; i++) Fn[i][0] += omni[i] * Vn.dx;
                    if (Vn.dy > 0) for (int i = 0; i < limit; i++) Fn[i][1] += omni[i] * Vn.dy;
                    if (Vn.dz > 0) for (int i = 0; i < limit; i++) Fn[i][2] += omni[i] * Vn.dz;
                }
            }
            return Fn;
        }

        /// <summary>
        /// Returns whether the direct sound is audible to the receiver.
        /// </summary>
        /// <param name="id">Index of the receiver</param>
        /// <returns>True if audible to the receiver or false if it is obstructed.</returns>
        public bool IsOccluded(int id)
        {
            return Validity[id];
        }

        /// <summary>
        /// Earliest time index of the arrival of direct sound.
        /// </summary>
        /// <param name="Rec_ID"></param>
        /// <returns></returns>
        public double Min_Time(int Rec_ID)
        {
            return Time_Pt[Rec_ID];
        }

        /// <summary>
        /// Time index of the arrival of direct sound.
        /// </summary>
        /// <param name="Rec_ID">Index of the receiver.</param>
        /// <returns></returns>
        public double Time(int Rec_ID)
        {
             return Time_Pt[Rec_ID];
        }

        /// <summary>
        /// The energy which reaches the receiver from direct sound.
        /// </summary>
        /// <param name="octave">Chosen Octave Band</param>
        /// <param name="Rec_ID">Index of the receiver.</param>
        /// <returns></returns>
        public double EnergyValue(int octave, int t, int Rec_ID)
        {
            if (t < 0 || t >= Io[Rec_ID][0].Length) return 0;

            if (octave >= BandCount) return EnergySum(Rec_ID, t);

            if (t < Io[Rec_ID][octave].Length)
            {
                return Io[Rec_ID][octave][t];
            }
            else
            {
                return 0;
            }
        }

        /// <summary>
        /// The combined energy of all octave bands.
        /// </summary>
        /// <param name="Rec_ID">The index of the receiver.</param>
        /// <returns></returns>
        public double EnergySum(int Rec_ID, int t)
        {
            if (t < Io[Rec_ID][0].Length)
            {
                double sum = 0;
                for (int band = 0; band < BandCount; band++) sum += Io[Rec_ID][band][t];
                return sum;
            }
            else
            {
                return 0;
            }
        }

        /// <summary>
        /// The energy which reaches the receiver from direct sound.
        /// </summary>
        /// <param name="octave">Chosen Octave Band</param>
        /// <param name="Rec_ID">Index of the receiver.</param>
        /// <returns></returns>
        public double[] EnergyValue(int octave, int Rec_ID)
        {
            if (octave >= BandCount) return EnergySum(Rec_ID);
            double[] E = new double[Io[Rec_ID][octave].Length]; 

            for (int i = 0; i < Io[Rec_ID][octave].Length; i++)
            {
                E[i] = Io[Rec_ID][octave][i];
            }

            return E;
        }

        /// <summary>
        /// The combined energy of all octave bands.
        /// </summary>
        /// <param name="Rec_ID">The index of the receiver.</param>
        /// <returns></returns>
        public double[] EnergySum(int Rec_ID)
        {
            double[] E = new double[Io[Rec_ID][0].Length];
            for(int i = 0; i < Io[Rec_ID][0].Length; i++)
            {
                for (int band = 0; band < BandCount; band++) E[i] += Io[Rec_ID][band][i];
            }
            return E;
        }

        public Hare.Geometry.Point Src_Origin
        {
            get 
            {
                return Src.Origin;
            }
        }

        public IEnumerable<Hare.Geometry.Point> Rec_Origin
        {
            get
            {
                foreach (Hare.Geometry.Point p in this.Receiver)
                {
                    yield return p;
                }
            }
        }

        public int rec_count
        {
            get 
            {
                return this.Receiver.Count();
            }
        }

        public double Cutoff_Time
        {
            get 
            {
                if (Receiver == null) return -1;
                return CO_Time;
            }
        }

        public double SampleRate
        {
            get
            {
                if (Receiver == null) return -1;
                return SampleFreq;
            }
        }

        public static Hare.Geometry.Point[] Origins(Direct_Sound[] D)
        {
            System.Collections.Generic.List<Hare.Geometry.Point> Orig = new System.Collections.Generic.List<Hare.Geometry.Point>();
            foreach (Direct_Sound Dir in D)
            {
                Orig.Add(Dir.Src_Origin);
            }
            return Orig.ToArray();
        }

        public virtual Vector[] Directions_Pos(int Octave, int Rec_Index, double alt, double azi, bool degrees)
        {
            int length = Dir_Rec_Pos[Rec_Index].GetLength(1);
            Vector[] V = new Vector[length];

            if (Octave == BandCount)
            {
                for (int oct = 0; oct < 7; oct++)
                {
                    for (int i = 0; i < length; i++)
                    {
                        V[i] = new Vector(Dir_Rec_Pos[Rec_Index][oct,i,0], Dir_Rec_Pos[Rec_Index][oct,i,1], Dir_Rec_Pos[Rec_Index][oct,i,2]);
                        V[i] = Utilities.PachTools.Rotate_Vector(Utilities.PachTools.Rotate_Vector(V[i], azi, 0, degrees), 0, alt, degrees);
                    }
                }
            }
            else
            {
                for (int i = 0; i < length; i++)
                {
                    V[i] = new Vector(Dir_Rec_Pos[Rec_Index][Octave,i,0], Dir_Rec_Pos[Rec_Index][Octave,i,1], Dir_Rec_Pos[Rec_Index][Octave,i,2]);
                    V[i] = Utilities.PachTools.Rotate_Vector(Utilities.PachTools.Rotate_Vector(V[i], azi, 0, degrees), 0, alt, degrees);
                }
            }
            return V;
        }

        public virtual Vector[] Directions_Neg(int Octave, int Rec_Index, double alt, double azi, bool degrees)
        {
            int length = Dir_Rec_Neg[Rec_Index].GetLength(1);
            Vector[] V = new Vector[length];

            if (Octave == BandCount)
            {
                for (int oct = 0; oct < 7; oct++)
                {
                    for (int i = 0; i < length; i++)
                    {
                        V[i] = new Vector(Dir_Rec_Neg[Rec_Index][oct,i,0], Dir_Rec_Neg[Rec_Index][oct,i,1], Dir_Rec_Neg[Rec_Index][oct,i,2]);
                        V[i] = Utilities.PachTools.Rotate_Vector(Utilities.PachTools.Rotate_Vector(V[i], azi, 0, degrees), 0, alt, degrees);
                    }
                }
            }
            else
            {
                for (int i = 0; i < length; i++)
                {
                    V[i] = new Vector(Dir_Rec_Neg[Rec_Index][Octave,i,0], Dir_Rec_Neg[Rec_Index][Octave,i,1], Dir_Rec_Neg[Rec_Index][Octave,i,2]);
                    V[i] = Utilities.PachTools.Rotate_Vector(Utilities.PachTools.Rotate_Vector(V[i], azi, 0, degrees), 0, alt, degrees);
                }
            }
            return V;
        }

        public virtual Vector[] Directions_Pos(int Octave, int Rec_Index, Vector V)
        {
            double l = Math.Sqrt(V.dz * V.dz + V.dx * V.dx);
            double azi = Math.Asin(V.dy / l);
            double alt = Math.Atan2(V.dx, V.dz);
            return Directions_Pos(Octave, Rec_Index, alt, azi, false);
        }

        public virtual Vector[] Directions_Neg(int Octave, int Rec_Index, Vector V)
        {
            double l = Math.Sqrt(V.dz * V.dz + V.dx * V.dx);
            double azi = Math.Asin(V.dy / l);
            double alt = Math.Atan2(V.dx, V.dz);
            return Directions_Neg(Octave, Rec_Index, alt, azi, false);
        }

        public double Dir_Energy(int Octave, int Rec_ID, int dir)
        {
            Vector Dir = Receiver[Rec_ID] - Src.Origin;
            Dir.Normalize();
            switch (dir)
            {
                case 0:
                    return Dir.dx * this.Io[Rec_ID][Octave][0];
                case 1:
                    return Dir.dy * this.Io[Rec_ID][Octave][0];
                case 2:
                    return Dir.dz * this.Io[Rec_ID][Octave][0];
                default:
                    throw new Exception("indexed directions must conform to 0 = x, 1 = y and 2 = z");
            }
        }

        public Vector[] Dir_Energy(int Octave, int Rec_ID)
        {
            Vector[] Vpos = Directions_Pos(Octave, Rec_ID, 0, 0, false);
            Vector[] Vneg = Directions_Neg(Octave, Rec_ID, 0, 0, false);
            Vector[] V = new Vector[Vpos.Length];

            for (int i = 0; i < V.Length; i++)
            {
                V[i] = Vpos[i] + Vneg[i];
                V[i].Normalize();
                double I = 0;
                if (Octave == BandCount)
                    for (int oct = 0; oct < BandCount; oct++) I += Io[Rec_ID][oct][i];
                else
                    I = Io[Rec_ID][Octave][0];
                
                V[i] *= I;
            }

            return V;
        }

        public Vector[] Dir_Energy(int Octave, int Rec_ID, double alt, double azi, bool degrees)
        {
            Vector[] Vpos = Directions_Pos(Octave, Rec_ID, alt, azi, degrees); 
            Vector[] Vneg = Directions_Neg(Octave, Rec_ID, alt, azi, degrees);
            Vector[] V = new Vector[Vpos.Length];

            for (int i = 0; i < V.Length; i++)
            {
                V[i] = Vpos[i] - Vneg[i];
                V[i].Normalize();
                V[i] *= Io[Rec_ID][Octave][i];
            }

            return V;
        }

        public Vector[] Dir_Energy(int Octave, int Rec_ID, Vector V)
        {
            double l = Math.Sqrt(V.dz * V.dz + V.dx * V.dx);
            double azi = Math.Asin(V.dy / l);
            double alt = Math.Atan2(V.dx, V.dz);
            return Dir_Energy(Octave, Rec_ID, alt, azi, false);
        }

        public Vector[] Dir_Energy_Sum(int Rec_ID, Vector V)
        {
            double l = Math.Sqrt(V.dz * V.dz + V.dx * V.dx);
            double azi = Math.Asin(V.dy / l);
            double alt = Math.Atan2(V.dx, V.dz);
            
            Vector[] D = new Vector[Dir_Rec_Pos[Rec_ID].GetLength(1)];
            for (int o = 0; o < BandCount; o++)
            {
                Vector[] Vf = new Vector[Dir_Rec_Pos[Rec_ID].GetLength(1)];
                Vector[] Vpos = Directions_Pos(o, Rec_ID, alt, azi, false);
                Vector[] Vneg = Directions_Neg(o, Rec_ID, alt, azi, false);
                for (int i = 0; i < D.Length; i++)
                {
                    Vf[i] = Vpos[i] - Vneg[i];
                    Vf[i].Normalize();
                    Vf[i] *= Io[Rec_ID][o][i];
                    D[i] += Vf[i];
                }
            } 
            return D;
        }

        public Vector[] Dir_Energy_Sum(int Rec_ID, double alt, double azi, bool degrees)
        {
            Vector[] D = new Vector[Dir_Rec_Pos[Rec_ID].GetLength(1)];
            for(int i = 0; i < D.Length; i++) D[i] = new Vector();
            for (int o = 0; o < BandCount; o++)
            {
                Vector[] Vf = new Vector[Dir_Rec_Pos[Rec_ID].GetLength(1)];
                Vector[] Vpos = Directions_Pos(o, Rec_ID, alt, azi, false);
                Vector[] Vneg = Directions_Neg(o, Rec_ID, alt, azi, false);
                for (int i = 0; i < D.Length; i++)
                {
                    Vf[i] = Vpos[i] - Vneg[i];
                    Vf[i].Normalize();
                    Vf[i] *= Io[Rec_ID][o][i];
                    D[i] += Vf[i];
                }
            }
            return D;
        }

        /// <summary>
        /// Adjusts the power of the source for an existing simulation.
        /// </summary>
        /// <param name="swl">The new Sound Power Level</param>
        /// <returns>A factor that can be used to adjust any other simulation types.</returns>
        public double[] Set_Power(double[] swl)
        {
            if (swl == null || swl.Length != BandCount) throw new ArgumentException("New source levels must match the simulation band count.");
            SWL = (double[])swl.Clone();
            double[] factor = new double[BandCount];
            for(int i = 0; i < BandCount; i++) factor[i] = Utilities.AcousticalMath.Intensity_SPL(swl[i]) / Src.SoundPower[i];
            for (int i = 0; i < BandCount; i++) Src.SoundPower[i] = Utilities.AcousticalMath.Intensity_SPL(swl[i]);
            for (int i = 0; i < this.Io.Length; i++) for (int j = 0; j < factor.Length; j++) for (int k = 0; k < this.Io[i][j].Length; k++) this.Io[i][j][k] *= factor[j];

            for (int i = 0; i < Dir_Rec_Pos.Length; i++) for (int j = 0; j < Dir_Rec_Pos[i].GetLength(0); j++) for (int k = 0; k < Dir_Rec_Pos[i].GetLength(1); k++) for (int l = 0; l < Dir_Rec_Pos[i].GetLength(2); l++)
                        {
                            Dir_Rec_Pos[i][j,k,l] *= (float)factor[j];
                            Dir_Rec_Neg[i][j,k,l] *= (float)factor[j];
                        }
            if (CoherentSpeakers)
                for (int receiver = 0; receiver < SpeakerArrivals.Length; receiver++)
                {
                    foreach (SpeakerArrival arrival in SpeakerArrivals[receiver])
                        for (int band = 0; band < BandCount; band++) arrival.Pressure[band] *= Math.Sqrt(factor[band]);
                    if (IndependentIo != null)
                        for (int band = 0; band < BandCount; band++)
                            for (int sample = 0; sample < IndependentIo[receiver][band].Length; sample++)
                            {
                                IndependentIo[receiver][band][sample] *= factor[band];
                                for (int axis = 0; axis < 3; axis++)
                                {
                                    IndependentDirPositive[receiver][band, sample, axis] *= (float)factor[band];
                                    IndependentDirNegative[receiver][band, sample, axis] *= (float)factor[band];
                                }
                            }
                }
            Create_Filter();
            return factor;
        }
        
        public double[][] Get_Filter(int Rec_ID, int Sampling_Frequency)
        {
            if (F == null && Sampling_Frequency == 44100 && CoherentSpeakers) Create_Filter();
            if (F == null || Sampling_Frequency != 44100)
            {
                return Create_Filter(SWL, Rec_ID, Sampling_Frequency);
            }
            else
            {
                return F;
            }
        }

        /// <summary>
        /// Creates the default 44100 Hz. Filter. This filter is used for display, and as needed for auralization.
        /// </summary>
        public void Create_Filter()
        {
            Create_Filter(true);
        }

        private void Create_Filter(bool pressureFilters)
        {
            filter_Receiver = 0;
            if (CoherentSpeakers && IndependentIo == null)
            {
                // The coherent results replace these buffers; retain the original samples without copying them.
                IndependentIo = Io.Select(receiver => receiver.Take(BandCount).ToArray()).ToArray();
                IndependentDirPositive = (float[][,,])Dir_Rec_Pos.Clone();
                IndependentDirNegative = (float[][,,])Dir_Rec_Neg.Clone();
            }
            // Mapping stores energy. Pressure can be reconstructed from arrivals for image-source summation.
            if (CoherentSpeakers) SpeakerBandPressure = mappingReceiver || SourceWaveforms != null ? null : new double[Receiver.Count][][];
            F = pressureFilters ? new double[Receiver.Count][] : null;
            Fdir = pressureFilters ? new double[Receiver.Count][][] : null;

            double[] p_mod = new double[BandCount];
            for (int i = 0; i < BandCount; i++) p_mod[i] = Math.Pow(10, (120 - SWL[i]) / 20);

            int inputFS = SampleFreq > 0 ? SampleFreq : 44100;
            const int outputFS = 44100;

            creatingFilters = true;
            try
            {
                int workers = Math.Min(Receiver.Count, System.Environment.ProcessorCount);
                if (CoherentSpeakers)
                {
                    long bytesPerWorker = 1;
                    foreach (List<SpeakerArrival> arrivals in SpeakerArrivals)
                    {
                        long responseLength = 16384;
                        foreach (SpeakerArrival arrival in arrivals)
                        {
                            double delay = arrival.Delays == null ? 0 : arrival.Delays.Max();
                            long samples = 16384 + (long)Math.Ceiling(delay * outputFS) + 2;
                            long length = 1;
                            while (length < samples) length *= 2;
                            responseLength = Math.Max(responseLength, length);
                        }
                        // Per-element cached responses plus FFT, bandpass and directional working buffers.
                        long cachedSamples = SourceWaveforms == null ? 16384 + 2 * responseLength : responseLength;
                        bytesPerWorker = Math.Max(bytesPerWorker, cachedSamples * sizeof(double) * arrivals.Count + responseLength * 128);
                    }
                    const long workingBudget = 256L * 1024 * 1024;
                    workers = Math.Min(workers, (int)Math.Max(1, workingBudget / bytesPerWorker));
                }
                Parallel.For(0, workers, worker =>
                {
                    for (int i = worker; i < Receiver.Count; i += workers)
                    {
                        try
                        {
                            if (pressureFilters)
                            {
                                int outputSamples = Math.Max(1, (int)Math.Ceiling((IndependentIo ?? Io)[i][0].Length * (double)outputFS / inputFS));
                                F[i] = new double[outputSamples + 16384];
                                Fdir[i] = new double[6][];
                                for (int j = 0; j < 6; j++) Fdir[i][j] = new double[outputSamples + 16384];

                                for (int t = 0; t < (IndependentIo ?? Io)[i][0].Length; t++)
                                {
                                    double[] pr = new double[BandCount];
                                    bool hasEnergy = false;
                                    for (int oct = 0; oct < BandCount; oct++)
                                    {
                                        double intensity = (IndependentIo ?? Io)[i][oct][t];
                                        if (intensity > 0) hasEnergy = true;
                                        pr[oct] = Math.Sqrt(Math.Max(0, intensity) * Rho_C[i]) * p_mod[oct];
                                    }
                                    if (!hasEnergy) continue;

                                    int t_out = (int)Math.Round(t * (double)outputFS / inputFS);
                                    double[] Pmin = Audio.Pach_SP.Filter.Transfer_Function(pr, outputFS, 16384, worker);
                                    for (int u = 0; u < Pmin.Length && t_out + u < F[i].Length; u++)
                                    {
                                        F[i][t_out + u] += Pmin[u];
                                    }

                                    Vector vpos = new Vector(), vneg = new Vector();
                                    for (int oct = 0; oct < BandCount; oct++)
                                    {
                                        vpos += new Vector(Math.Abs((IndependentDirPositive ?? Dir_Rec_Pos)[i][oct, t, 0]), Math.Abs((IndependentDirPositive ?? Dir_Rec_Pos)[i][oct, t, 1]), Math.Abs((IndependentDirPositive ?? Dir_Rec_Pos)[i][oct, t, 2]));
                                        vneg += new Vector(Math.Abs((IndependentDirNegative ?? Dir_Rec_Neg)[i][oct, t, 0]), Math.Abs((IndependentDirNegative ?? Dir_Rec_Neg)[i][oct, t, 1]), Math.Abs((IndependentDirNegative ?? Dir_Rec_Neg)[i][oct, t, 2]));
                                    }

                                    for (int j = 0; j < 3; j++)
                                    {
                                        for (int k = 0; k < Pmin.Length && t_out + k < Fdir[i][0].Length; k++)
                                        {
                                            int j2 = 2 * j;
                                            Fdir[i][j2][t_out + k] += Pmin[k] * Math.Sqrt(vpos.byint(j));
                                            Fdir[i][j2 + 1][t_out + k] += Pmin[k] * Math.Sqrt(vneg.byint(j));
                                        }
                                    }
                                }
                            }
                            if (CoherentSpeakers)
                            {
                                foreach (SpeakerArrival arrival in SpeakerArrivals[i]) arrival.ReuseResponse = true;
                                int[] dimensions = { 1, 4, 2, 5, 3, 6 };
                                if (pressureFilters)
                                {
                                    double[] coherentFilter = Coherent_Filter(i, outputFS, BandCount, SWL, 0, worker);
                                    if (F[i].Length < coherentFilter.Length) Array.Resize(ref F[i], coherentFilter.Length);
                                    for (int sample = 0; sample < coherentFilter.Length; sample++) F[i][sample] += coherentFilter[sample];
                                    for (int direction = 0; direction < 6; direction++)
                                    {
                                        double[] response = Coherent_Filter(i, outputFS, BandCount, SWL, dimensions[direction], worker);
                                        if (Fdir[i][direction].Length < response.Length) Array.Resize(ref Fdir[i][direction], response.Length);
                                        for (int sample = 0; sample < response.Length; sample++) Fdir[i][direction][sample] += response[sample];
                                    }
                                }
                                if (SpeakerBandPressure != null) SpeakerBandPressure[i] = new double[BandCount][];
                                int sourceSamples = 0;
                                if (SourceWaveforms != null && !SPL_Only)
                                {
                                    double origin = Math.Floor(Time_Pt[i] * outputFS) / outputFS;
                                    foreach (SpeakerArrival arrival in SpeakerArrivals[i])
                                    {
                                        double relativeTime = Math.Max(0, arrival.Time - origin);
                                        int start = (int)Math.Floor(relativeTime * outputFS);
                                        double delay = (arrival.Delays == null ? 0 : arrival.Delays.Max()) + Math.Max(0, relativeTime - start / (double)outputFS);
                                        int length = 16384;
                                        if (delay > 0)
                                            while (length < 16384 + (int)Math.Ceiling(delay * outputFS) + 1) length = checked(length * 2);
                                        sourceSamples = Math.Max(sourceSamples, (int)Math.Ceiling((start + length) * (double)inputFS / outputFS));
                                    }
                                }
                                for (int band = 0; band < BandCount; band++)
                                {
                                    double[] pressure = Coherent_Filter(i, outputFS, band, null, 0, worker);
                                    int pressureOrigin = PressureOriginSample(outputFS);
                                    if (SpeakerBandPressure != null) SpeakerBandPressure[i][band] = pressure;
                                    int samples = SPL_Only ? 1 : Math.Max(sourceSamples, Math.Max(IndependentIo[i][band].Length, (int)Math.Ceiling(pressure.Length * (double)inputFS / outputFS)));
                                    Io[i][band] = new double[samples];
                                    Array.Copy(IndependentIo[i][band], Io[i][band], Math.Min(samples, IndependentIo[i][band].Length));
                                    for (int sample = 0; sample < pressure.Length; sample++)
                                        Io[i][band][SPL_Only ? 0 : Math.Min(samples - 1, Math.Max(0, (int)((sample - pressureOrigin) * (double)inputFS / outputFS)))] += pressure[sample] * pressure[sample] / Rho_C[i];
                                    if (band == 0)
                                    {
                                        Dir_Rec_Pos[i] = new float[BandCount, Io[i][0].Length, 3];
                                        Dir_Rec_Neg[i] = new float[BandCount, Io[i][0].Length, 3];
                                    }
                                    for (int sample = 0; sample < IndependentIo[i][band].Length; sample++)
                                        for (int axis = 0; axis < 3; axis++)
                                        {
                                            Dir_Rec_Pos[i][band, sample, axis] = IndependentDirPositive[i][band, sample, axis];
                                            Dir_Rec_Neg[i][band, sample, axis] = IndependentDirNegative[i][band, sample, axis];
                                        }
                                    for (int direction = 0; direction < 6; direction++)
                                    {
                                        double[] directional = Coherent_Filter(i, outputFS, band, null, dimensions[direction], worker);
                                        for (int sample = 0; sample < directional.Length; sample++)
                                        {
                                            int index = SPL_Only ? 0 : Math.Min(Io[i][band].Length - 1, Math.Max(0, (int)((sample - pressureOrigin) * (double)inputFS / outputFS)));
                                            float energy = (float)(directional[sample] * directional[sample] / Rho_C[i]);
                                            if (direction % 2 == 0) Dir_Rec_Pos[i][band, index, direction / 2] += energy;
                                            else Dir_Rec_Neg[i][band, index, direction / 2] += energy;
                                        }
                                    }
                                }
                            }
                        }
                        finally
                        {
                            if (CoherentSpeakers) foreach (SpeakerArrival arrival in SpeakerArrivals[i])
                            {
                                arrival.ReuseResponse = false;
                                arrival.Response = arrival.DelayedResponse = arrival.BandResponse = arrival.ResponseSWL = null;
                            }
                        }
                        System.Threading.Interlocked.Increment(ref filter_Receiver);
                    }
                });
            }
            finally { creatingFilters = false; }
        }

        /// <summary>Pressure sum for speaker members, relative to the floor of the common direct-arrival time.</summary>
        public double[] Coherent_Filter(int receiver, int sampleFrequency, int band, double[] referenceSWL = null, int dimension = 0)
        {
            return Coherent_Filter(receiver, sampleFrequency, band, referenceSWL, dimension, 0);
        }

        private double[] Coherent_Filter(int receiver, int sampleFrequency, int band, double[] referenceSWL, int dimension, int threadid)
        {
            if (!CoherentSpeakers) return new double[0];
            if (referenceSWL == null && dimension == 0 && sampleFrequency == 44100 && band < BandCount &&
                SpeakerBandPressure != null && SpeakerBandPressure[receiver] != null && SpeakerBandPressure[receiver][band] != null)
                return SpeakerBandPressure[receiver][band];
            double[] result = new double[1];
            double origin = Math.Floor(Time_Pt[receiver] * sampleFrequency) / sampleFrequency;
            foreach (SpeakerArrival arrival in SpeakerArrivals[receiver])
            {
                double weight = 1;
                if (dimension > 0)
                {
                    double component = arrival.Direction.byint((dimension - 1) % 3);
                    weight = Math.Sqrt(Math.Max(0, dimension <= 3 ? component : -component));
                    if (weight == 0) continue;
                }
                double[] amplitudes = (double[])arrival.Pressure.Clone();
                if (referenceSWL != null)
                    for (int b = 0; b < BandCount; b++) amplitudes[b] *= Math.Pow(10, (120 - referenceSWL[b]) / 20);
                double maximumAmplitude = amplitudes.Max();
                if (maximumAmplitude == 0) continue;
                double relativeTime = Math.Max(0, arrival.Time - origin);
                int start = (int)Math.Floor(relativeTime * sampleFrequency);
                double fraction = relativeTime - start / (double)sampleFrequency;
                bool reuse = arrival.ReuseResponse && arrival.Response != null && arrival.ResponseRate == sampleFrequency &&
                    (referenceSWL == null ? arrival.ResponseSWL == null : arrival.ResponseSWL != null && referenceSWL.SequenceEqual(arrival.ResponseSWL));
                if (SourceWaveforms != null)
                {
                    double[] sourceResponse;
                    if (reuse && arrival.ResponseBand == band) sourceResponse = arrival.Response;
                    else
                    {
                        sourceResponse = SourceWaveforms.Response(arrival.SourceIndex, amplitudes, band, arrival.Delays, Math.Max(0, fraction), sampleFrequency, threadid);
                        if (arrival.ReuseResponse)
                        {
                            arrival.Response = sourceResponse;
                            arrival.ResponseRate = sampleFrequency;
                            arrival.ResponseBand = band;
                            arrival.ResponseSWL = referenceSWL == null ? null : (double[])referenceSWL.Clone();
                        }
                    }
                    if (result.Length < start + sourceResponse.Length) Array.Resize(ref result, start + sourceResponse.Length);
                    for (int sample = 0; sample < sourceResponse.Length; sample++) result[start + sample] += weight * sourceResponse[sample];
                    continue;
                }
                double[] response = reuse ? arrival.Response : Audio.Pach_SP.Filter.Transfer_Function(amplitudes.Select(value => value / maximumAmplitude).ToArray(), sampleFrequency, 16384, threadid);
                if (!reuse)
                    for (int sample = 0; sample < response.Length; sample++) response[sample] *= maximumAmplitude;
                double[] delayed = reuse ? arrival.DelayedResponse : Audio.Pach_SP.Fractional_Delay(response, arrival.Delays, Math.Max(0, fraction), sampleFrequency, threadid);
                if (arrival.ReuseResponse && !reuse)
                {
                    arrival.Response = response;
                    arrival.DelayedResponse = delayed;
                    arrival.ResponseRate = sampleFrequency;
                    arrival.ResponseSWL = referenceSWL == null ? null : (double[])referenceSWL.Clone();
                    arrival.ResponseBand = -1;
                    arrival.BandResponse = null;
                }
                if (band < BandCount)
                {
                    if (reuse && arrival.ResponseBand == band && arrival.BandResponse != null) delayed = arrival.BandResponse;
                    else
                    {
                        double[] reference = ThirdOctave ? Audio.Pach_SP.FIR_Third_Bandpass(response, band, sampleFrequency, threadid) : Audio.Pach_SP.FIR_Bandpass(response, band, sampleFrequency, threadid);
                        delayed = ThirdOctave ? Audio.Pach_SP.FIR_Third_Bandpass(delayed, band, sampleFrequency, threadid) : Audio.Pach_SP.FIR_Bandpass(delayed, band, sampleFrequency, threadid);
                        double sum = reference.Sum(value => value * value);
                        double scale = sum > 0 ? amplitudes[band] / Math.Sqrt(sum) : 0;
                        for (int sample = 0; sample < delayed.Length; sample++) delayed[sample] *= scale;
                        if (arrival.ReuseResponse)
                        {
                            arrival.ResponseBand = band;
                            arrival.BandResponse = delayed;
                        }
                    }
                }
                if (result.Length < start + delayed.Length) Array.Resize(ref result, start + delayed.Length);
                for (int sample = 0; sample < delayed.Length; sample++) result[start + sample] += weight * delayed[sample];
            }
            return result;
        }

        /// <summary>
        /// Creates a Filter with a custom sampling frequency. This filter is used for auralization. 
        /// </summary>
        public double[] Create_Filter(double[] SWL, int Rec_ID, int dim, int Sampling_Frequency)
        {
            int inputFS = SampleFreq > 0 ? SampleFreq : 44100;
            int outputSamples = Math.Max(1, (int)Math.Ceiling(Io[Rec_ID][0].Length * (double)Sampling_Frequency / inputFS));
            double[] F_out = new double[outputSamples + 16384];
            double scale = Math.Sqrt(16384);

            double[] p_mod = new double[BandCount];
            for (int i = 0; i < BandCount; i++) p_mod[i] = Math.Pow(10, (120 - SWL[i]) / 20);

            if (dim == 0)
            {
                for (int t = 0; t < (IndependentIo ?? Io)[Rec_ID][0].Length; t++)
                {
                    double[] pr = new double[BandCount];
                    bool hasEnergy = false;
                    for (int oct = 0; oct < BandCount; oct++)
                    {
                        double intensity = (IndependentIo ?? Io)[Rec_ID][oct][t];
                        if (intensity > 0) hasEnergy = true;
                        pr[oct] = Math.Sqrt(Math.Max(0, intensity) * Rho_C[Rec_ID]) * p_mod[oct];
                    }
                    if (!hasEnergy) continue;

                    int t_out = (int)Math.Round(t * (double)Sampling_Frequency / inputFS);
                    double[] Pmin = Audio.Pach_SP.Filter.Transfer_Function(pr, Sampling_Frequency, 16384, 0);
                    for (int u = 0; u < Pmin.Length && t_out + u < F_out.Length; u++)
                    {
                        F_out[t_out + u] += Pmin[u];
                    }
                }
            }
            else
            {
                for (int t = 0; t < (IndependentIo ?? Io)[Rec_ID][0].Length; t++)
                {
                    double[] pr = new double[BandCount];
                    bool hasEnergy = false;
                    for (int oct = 0; oct < BandCount; oct++)
                    {
                        double intensity = (IndependentIo ?? Io)[Rec_ID][oct][t];
                        if (intensity > 0) hasEnergy = true;
                        pr[oct] = Math.Sqrt(Math.Max(0, intensity) * Rho_C[Rec_ID]) * p_mod[oct];
                    }
                    if (!hasEnergy) continue;

                    double[] Pmin = Audio.Pach_SP.Filter.Transfer_Function(pr, Sampling_Frequency, 16384, 0);

                    Vector vpos = new Vector(), vneg = new Vector();
                    for (int oct = 0; oct < BandCount; oct++)
                    {
                        vpos += new Vector(Math.Abs((IndependentDirPositive ?? Dir_Rec_Pos)[Rec_ID][oct,t,0]), Math.Abs((IndependentDirPositive ?? Dir_Rec_Pos)[Rec_ID][oct,t,1]), Math.Abs((IndependentDirPositive ?? Dir_Rec_Pos)[Rec_ID][oct,t,2]));
                        vneg += new Vector(Math.Abs((IndependentDirNegative ?? Dir_Rec_Neg)[Rec_ID][oct,t,0]), Math.Abs((IndependentDirNegative ?? Dir_Rec_Neg)[Rec_ID][oct,t,1]), Math.Abs((IndependentDirNegative ?? Dir_Rec_Neg)[Rec_ID][oct,t,2]));
                    }

                    double length = Math.Sqrt(vpos.dx * vpos.dx + vneg.dx * vneg.dx + vpos.dy * vpos.dy + vneg.dy * vneg.dy + vpos.dz * vpos.dz + vneg.dz * vneg.dz);
                    if (length <= 0) continue;
                    vpos /= length;
                    vneg /= length;

                    double directionWeight = (dim < 4) ? vpos.byint(dim - 1) : vneg.byint(dim - 4);
                    int t_out = (int)Math.Round(t * (double)Sampling_Frequency / inputFS);
                    for (int k = 0; k < Pmin.Length && t_out + k < F_out.Length; k++)
                    {
                        F_out[t_out + k] += Pmin[k] * directionWeight;
                    }
                }
            }

            if (CoherentSpeakers)
            {
                double[] response = Coherent_Filter(Rec_ID, Sampling_Frequency, BandCount, SWL, dim);
                if (F_out.Length < response.Length) Array.Resize(ref F_out, response.Length);
                for (int sample = 0; sample < response.Length; sample++) F_out[sample] += response[sample];
            }
            return F_out;
        }

        /// <summary>
        /// Creates a Filter with a custom sampling frequency. This filter is used for auralization. 
        /// </summary>
        public double[][] Create_Filter(double[] SWL, int Rec_ID, int Sampling_Frequency)
        {
            double[][] F_out = new double[7][];
            double scale = Math.Sqrt(16384);

            double[] p_mod = new double[SWL.Length];
            for (int i = 0; i < SWL.Length; i++) p_mod[i] = Math.Pow(10, (120 - SWL[i]) / 20);

            int inputFS = SampleFreq > 0 ? SampleFreq : 44100;
            int outputSamples = Math.Max(1, (int)Math.Ceiling(Io[Rec_ID][0].Length * (double)Sampling_Frequency / inputFS));
            F_out[0] = new double[outputSamples + 16384];
            for (int j = 1; j < 7; j++) F_out[j] = new double[outputSamples + 16384];

            for (int t = 0; t < (IndependentIo ?? Io)[Rec_ID][0].Length; t++)
            {
                double[] pr = new double[SWL.Length];
                bool hasEnergy = false;
                for (int oct = 0; oct < SWL.Length; oct++)
                {
                    double intensity = (IndependentIo ?? Io)[Rec_ID][oct][t];
                    if (intensity > 0) hasEnergy = true;
                    pr[oct] = AcousticalMath.Pressure_Intensity(Math.Max(0, intensity), Rho_C[Rec_ID]) * p_mod[oct];
                }
                if (!hasEnergy) continue;

                int t_out = (int)Math.Round(t * (double)Sampling_Frequency / inputFS);
                double[] Pmin = Audio.Pach_SP.Filter.Transfer_Function(pr, Sampling_Frequency, 16384, 0);
                for (int u = 0; u < Pmin.Length && t_out + u < F_out[0].Length; u++)
                {
                    F_out[0][t_out + u] += Pmin[u];
                }

                Vector vpos = new Vector(), vneg = new Vector();
                for (int oct = 0; oct < BandCount; oct++)
                {
                    vpos += new Vector(Math.Abs((IndependentDirPositive ?? Dir_Rec_Pos)[Rec_ID][oct,t,0]), Math.Abs((IndependentDirPositive ?? Dir_Rec_Pos)[Rec_ID][oct,t,1]), Math.Abs((IndependentDirPositive ?? Dir_Rec_Pos)[Rec_ID][oct,t,2]));
                    vneg += new Vector(Math.Abs((IndependentDirNegative ?? Dir_Rec_Neg)[Rec_ID][oct,t,0]), Math.Abs((IndependentDirNegative ?? Dir_Rec_Neg)[Rec_ID][oct,t,1]), Math.Abs((IndependentDirNegative ?? Dir_Rec_Neg)[Rec_ID][oct,t,2]));
                }

                double length = Math.Sqrt(vpos.dx * vpos.dx + vneg.dx * vneg.dx + vpos.dy * vpos.dy + vneg.dy * vneg.dy + vpos.dz * vpos.dz + vneg.dz * vneg.dz);
                if (length <= 0) continue;
                vpos /= length;
                vneg /= length;

                for (int j = 0; j < 3; j++)
                {
                    for (int k = 0; k < Pmin.Length && t_out + k < F_out[0].Length; k++)
                    {
                        int j2 = 2 * j;
                        F_out[j2 + 1][t_out + k] += Pmin[k] * vpos.byint(j);
                        F_out[j2 + 2][t_out + k] += Pmin[k] * vneg.byint(j);
                    }
                }
            }

            if (CoherentSpeakers)
            {
                int[] dimensions = { 0, 1, 4, 2, 5, 3, 6 };
                for (int direction = 0; direction < 7; direction++)
                {
                    double[] response = Coherent_Filter(Rec_ID, Sampling_Frequency, BandCount, SWL, dimensions[direction]);
                    if (F_out[direction].Length < response.Length) Array.Resize(ref F_out[direction], response.Length);
                    for (int sample = 0; sample < response.Length; sample++) F_out[direction][sample] += response[sample];
                }
            }
            return F_out;
        }

        private void Record_Line_Segment(ref List<double> t, ref List<double[]> I, ref List<Vector> d, int rec_id)
        {
            int no_of_bands = Io[rec_id].Length;
            if (mappingReceiver || SPL_Only || t.Count < 5)
            {
                for (int j = 0; j < t.Count; j++)
                {
                    if (I[j] == null) continue;
                    int time = SPL_Only ? 0 : mappingReceiver
                        ? Math.Max(0, (int)Math.Floor((t[j] - Time_Pt[rec_id]) * SampleFreq))
                        : (int)(t[j] * SampleRate);
                    if (mappingReceiver && time >= Io[rec_id][0].Length) continue;
                    for (int oct = 0; oct < no_of_bands; oct++)
                    {
                        if (time >= Io[rec_id][oct].Length || Io[rec_id][oct][time] == double.NaN)
                            return;
                        
                        Io[rec_id][oct][time] += I[j][oct];

                        if (d[j].dx > 0) this.Dir_Rec_Pos[rec_id][oct,time,0] += (float)(d[j].dx * I[j][oct]);
                        else this.Dir_Rec_Neg[rec_id][oct, time, 0] += (float)(d[j].dx * I[j][oct]);
                        if (d[j].dy > 0) this.Dir_Rec_Pos[rec_id][oct, time, 1] += (float)(d[j].dy * I[j][oct]);
                        else this.Dir_Rec_Neg[rec_id][oct, time, 1] += (float)(d[j].dy * I[j][oct]);
                        if (d[j].dz > 0) this.Dir_Rec_Pos[rec_id][oct, time, 2] += (float)(d[j].dz * I[j][oct]);
                        else this.Dir_Rec_Neg[rec_id][oct, time, 2] += (float)(d[j].dz * I[j][oct]);
                    }
                }

                t.Clear();
                I.Clear();
                d.Clear();

                return;
            }

            if (t.Count > 4)
            {

                SortedDictionary<double, double> ti = new SortedDictionary<double, double>();

                double[] t_dump = new double[t.Count];
                double[][] I_dump = new double[no_of_bands][];
                double[][] xp_dump = new double[no_of_bands][];
                double[][] xn_dump = new double[no_of_bands][];
                double[][] yp_dump = new double[no_of_bands][];
                double[][] yn_dump = new double[no_of_bands][];
                double[][] zp_dump = new double[no_of_bands][];
                double[][] zn_dump = new double[no_of_bands][];

                double dt = 1d / (double)SampleFreq;

                double tmin = double.PositiveInfinity;
                double tmax = double.NegativeInfinity;
                for (int oct = 0; oct < I_dump.Length; oct++)
                {
                    I_dump[oct] = new double[t.Count];
                    xp_dump[oct] = new double[t.Count];
                    xn_dump[oct] = new double[t.Count];
                    yp_dump[oct] = new double[t.Count];
                    yn_dump[oct] = new double[t.Count];
                    zp_dump[oct] = new double[t.Count];
                    zn_dump[oct] = new double[t.Count];
                }

                for (int i = 0; i < t.Count; i++)
                {
                    Vector v = d[i];
                    t_dump[i] = t[i];
                    tmin = Math.Min(t[i], tmin);
                    tmax = Math.Max(t[i], tmax);
                    double log10Eps = Math.Log10(1E-12);    

                    for (int oct = 0; oct < no_of_bands; oct++)
                    {
                        I_dump[oct][i] = Math.Log10(I[i][oct]);
                        if (v.dx > 0)
                        {
                            xp_dump[oct][i] = Math.Log10(Math.Abs(I[i][oct] * v.dx));
                            xn_dump[oct][i] = log10Eps;
                        }
                        else
                        {
                            xn_dump[oct][i] = Math.Log10(Math.Abs(I[i][oct] * v.dx));
                            xp_dump[oct][i] = log10Eps;
                        }
                        if (v.dy > 0)
                        {
                            yp_dump[oct][i] = Math.Log10(Math.Abs(I[i][oct] * v.dy));
                            yn_dump[oct][i] = log10Eps;
                        }
                        else
                        {
                            yn_dump[oct][i] = Math.Log10(Math.Abs(I[i][oct] * v.dy));
                            yp_dump[oct][i] = log10Eps;
                        }
                        if (v.dz > 0)
                        {
                            zp_dump[oct][i] = Math.Log10(Math.Abs(I[i][oct] * v.dz));
                            zn_dump[oct][i] = log10Eps;
                        }
                        else
                        {
                            zn_dump[oct][i] = Math.Log10(Math.Abs(I[i][oct] * v.dz));
                            zp_dump[oct][i] = log10Eps;
                        }
                    }
                }

                MathNet.Numerics.Interpolation.CubicSpline[] I_Spline = new MathNet.Numerics.Interpolation.CubicSpline[no_of_bands];
                MathNet.Numerics.Interpolation.CubicSpline[] xp_Spline = new MathNet.Numerics.Interpolation.CubicSpline[no_of_bands];
                MathNet.Numerics.Interpolation.CubicSpline[] xn_Spline = new MathNet.Numerics.Interpolation.CubicSpline[no_of_bands];
                MathNet.Numerics.Interpolation.CubicSpline[] yp_Spline = new MathNet.Numerics.Interpolation.CubicSpline[no_of_bands];
                MathNet.Numerics.Interpolation.CubicSpline[] yn_Spline = new MathNet.Numerics.Interpolation.CubicSpline[no_of_bands];
                MathNet.Numerics.Interpolation.CubicSpline[] zp_Spline = new MathNet.Numerics.Interpolation.CubicSpline[no_of_bands];
                MathNet.Numerics.Interpolation.CubicSpline[] zn_Spline = new MathNet.Numerics.Interpolation.CubicSpline[no_of_bands];

                for (int oct = 0; oct < no_of_bands; oct++)
                {
                    I_Spline[oct] = MathNet.Numerics.Interpolation.CubicSpline.InterpolateAkima(t_dump, I_dump[oct]);
                    xp_Spline[oct] = MathNet.Numerics.Interpolation.CubicSpline.InterpolateAkima(t_dump, xp_dump[oct]);
                    xn_Spline[oct] = MathNet.Numerics.Interpolation.CubicSpline.InterpolateAkima(t_dump, xn_dump[oct]);
                    yp_Spline[oct] = MathNet.Numerics.Interpolation.CubicSpline.InterpolateAkima(t_dump, yp_dump[oct]);
                    yn_Spline[oct] = MathNet.Numerics.Interpolation.CubicSpline.InterpolateAkima(t_dump, yn_dump[oct]);
                    zp_Spline[oct] = MathNet.Numerics.Interpolation.CubicSpline.InterpolateAkima(t_dump, zp_dump[oct]);
                    zn_Spline[oct] = MathNet.Numerics.Interpolation.CubicSpline.InterpolateAkimaSorted(t_dump, zn_dump[oct]);
                }
                int taumin = (int)Math.Ceiling(tmin / dt);
                int taumax = (int)Math.Floor(tmax / dt);

                //if (Io[rec_id][0].Length < Io[rec_id][0].Length)
                //{
                //    int tau_present = Io[rec_id][0].Length;
                //    //resize the intensity histograms...
                //    for (int oct = 0; oct < no_of_bands; oct++)
                //    { 
                //        Array.Resize(ref Dir_Rec_Pos[rec_id][oct], Io[rec_id][oct].Length);
                //        Array.Resize(ref Dir_Rec_Neg[rec_id][oct], Io[rec_id][oct].Length);
                //        for (int j = tau_present; j < Io[rec_id][oct].Length; j++)
                //        {
                //            Dir_Rec_Pos[rec_id][oct][j] = new float[3];
                //            Dir_Rec_Neg[rec_id][oct][j] = new float[3];
                //        }
                //    }
                //}
                int newSampleCount = taumax;
                int currentSampleCount = Dir_Rec_Pos[rec_id].GetLength(1);

                if (newSampleCount > currentSampleCount)
                {
                    // Allocate new 3D containers [Octaves, Time, Axis]
                    float[,,] newPosArray = new float[BandCount, newSampleCount, 3];
                    float[,,] newNegArray = new float[BandCount, newSampleCount, 3];

                    // copy current array: 8 octaves * current samples * 3 axis * 4 bytes/float
                    int bytesToCopy = 8 * currentSampleCount * 3 * sizeof(float);
                    Buffer.BlockCopy(Dir_Rec_Pos[rec_id], 0, newPosArray, 0, bytesToCopy);
                    Buffer.BlockCopy(Dir_Rec_Neg[rec_id], 0, newNegArray, 0, bytesToCopy);

                    Dir_Rec_Pos[rec_id] = newPosArray;
                    Dir_Rec_Neg[rec_id] = newNegArray;

                    for(int oct = 0; oct < BandCount; oct++)
                    {
                        Io[rec_id][oct] = new double[newSampleCount];
                    }

                }

                //Adjust for energy differential between what might be two different sample rates...
                for (int tau = taumin; tau < taumax; tau++)//Io[rec_id][0].Length; tau++)
                {
                    for (int oct = 0; oct < no_of_bands; oct++)
                    {
                        double tdbl = (double)tau * dt;
                        // Check for valid spline before usage (Double safety)
                        if (I_Spline[oct] != null)
                        {
                            double spl = I_Spline[oct].Interpolate(tdbl);
                            Io[rec_id][oct][tau] += Math.Pow(10, spl);
                        }

                        if (xp_Spline != null) this.Dir_Rec_Pos[rec_id][oct, tau, 0] += (float)(Math.Pow(10, xp_Spline[oct].Interpolate(tdbl)));
                        if (xn_Spline != null) this.Dir_Rec_Neg[rec_id][oct, tau, 0] += (float)(Math.Pow(10, xn_Spline[oct].Interpolate(tdbl)));
                        if (yp_Spline != null) this.Dir_Rec_Pos[rec_id][oct, tau, 1] += (float)(Math.Pow(10, yp_Spline[oct].Interpolate(tdbl)));
                        if (yn_Spline != null) this.Dir_Rec_Neg[rec_id][oct, tau, 1] += (float)(Math.Pow(10, yn_Spline[oct].Interpolate(tdbl)));
                        if (zp_Spline != null) this.Dir_Rec_Pos[rec_id][oct, tau, 2] += (float)(Math.Pow(10, zp_Spline[oct].Interpolate(tdbl)));
                        if (zn_Spline != null) this.Dir_Rec_Neg[rec_id][oct, tau, 2] += (float)(Math.Pow(10, zn_Spline[oct].Interpolate(tdbl)));
                    }
                }
            }

            t.Clear();
            I.Clear();
            d.Clear();
        }

        private bool AttenuateScreenedLineSample(Point source, int rec_id, ScreenEdge[] screenEdges, ScreenSearch search,
            double[] air, double tributary, double[] power, ScreenPerimeter perimeter, int blocker)
        {
            Point[] path = null;
            double dist = 0;
            double[] attenuation = Process_Screen_Attenuation(source, rec_id, screenEdges, search, ref path, ref dist, perimeter, blocker);
            if (path == null) return false;

            double spread = 4 * Math.PI * dist * dist * tributary;
            for (int oct = 0; oct < BandCount; oct++)
            {
                power[oct] *= attenuation[oct];
                power[oct] *= Math.Pow(10, -.1 * air[oct] * dist) / spread;
            }
            Room.AttenuatePath(power, path);
            return true;
        }

        private void Line_Calculation(LineSource ls, int rec_id, Random i_rnd, ScreenEdge[] screenEdges, ScreenPerimeter[] screenPerimeters,
            System.Threading.ThreadLocal<ScreenSearch> search, ParallelOptions screenParallelism, System.Threading.SemaphoreSlim spareScreenWorkers)
        {
            double limit = double.PositiveInfinity;
            double tprev = 0;
            int t_incline = 0;
            if (!mappingReceiver)
            {
                ls.ClosestPoint(Receiver[rec_id], out int h_sel, out _);
                double d1 = (Receiver[rec_id] - ls.Samples[h_sel][0]).Length();
                double d2 = (Receiver[rec_id] - ls.Samples[h_sel][1]).Length();
                t_incline = (d2 - d1) < 0 ? 1 : -1;
            }

            bool batchSamples = spareScreenWorkers != null;
            bool usePolygonHit = ScreenPerimeterLookup && Room is Polygon_Scene;
            int processors = System.Environment.ProcessorCount;
            const int samplesPerWorker = 128;
            int estimatedCapacity = ls.Samples.Sum(samples => samples.Length);
            if (batchSamples) estimatedCapacity = Math.Min(estimatedCapacity, samplesPerWorker);

            List<double> time = new List<double>(estimatedCapacity);
            List<double[]> I = new List<double[]>(estimatedCapacity);
            List<Vector> I_d = new List<Vector>(estimatedCapacity);
            double[] air = Room.Attenuation(0, ThirdOctave);
            List<(int Arrival, Point Source, ScreenPerimeter Perimeter, int Blocker)> pending = screenParallelism == null
                ? null : new List<(int Arrival, Point Source, ScreenPerimeter Perimeter, int Blocker)>();
            var batch = batchSamples ? new (double Time, double[] Power, Vector Direction, bool Valid)[estimatedCapacity] : null;
            int[] rayIds = batchSamples ? new int[estimatedCapacity] : null;

            for (int height_group = 0; height_group < ls.Samples.Length; height_group++)
            {
                Hare.Geometry.Point[] height_samples = ls.Samples[height_group];
                // The group spectrum already contains the curve length. Each mapping sample represents one share of that power.
                double local_trib = mappingReceiver ? height_samples.Length : SampleFreq / ls.ElementsPerMeter;

                if (batchSamples && height_samples.Length >= 4)
                {
                    for (int first = 0; first < height_samples.Length;)
                    {
                        int remainingReceivers = Math.Max(1, Receiver.Count - System.Threading.Volatile.Read(ref current_Receiver));
                        int workers = Math.Min((processors - 1) / remainingReceivers + 1, (height_samples.Length - first) / 2);
                        void Trace(int i)
                        {
                            int sample = first + i;
                            Point source = height_samples[sample];
                            Vector dir = Receiver[rec_id] - source;
                            double dist = dir.Length();
                            dir.Normalize();
                            double[] power = Trace_Sample(source, dir, dist, local_trib, rayIds[i], ls.DirPower(dir, height_group, sample), out bool valid);
                            batch[i] = (dist / C_Sound, power, dir, valid);
                        }

                        int extra = 0, count;
                        try
                        {
                            while (extra + 1 < workers && spareScreenWorkers.Wait(0)) extra++;

                            // Recheck available workers between batches and grow scratch only as needed.
                            count = Math.Min(samplesPerWorker * (extra + 1), height_samples.Length - first);
                            if (count > batch.Length)
                            {
                                Array.Resize(ref batch, count);
                                Array.Resize(ref rayIds, count);
                            }
                            for (int i = 0; i < count; i++) rayIds[i] = i_rnd.Next();
                            if (extra == 0)
                                for (int i = 0; i < count; i++) Trace(i);
                            else Parallel.For(0, count, new ParallelOptions { MaxDegreeOfParallelism = extra + 1 }, Trace);
                        }
                        finally
                        {
                            if (extra > 0) spareScreenWorkers.Release(extra);
                        }

                        // Histograms are shared within this receiver. Commit in source-sample order.
                        for (int i = 0; i < count; i++)
                        {
                            var sample = batch[i];
                            if (sample.Power == null) continue;
                            Validity[rec_id] |= sample.Valid;
                            time.Add(sample.Time);
                            I.Add(sample.Power);
                            I_d.Add(sample.Direction);
                        }
                        if (time.Count > 0) Record_Line_Segment(ref time, ref I, ref I_d, rec_id);
                        Array.Clear(batch, 0, count);
                        first += count;
                    }
                    continue;
                }

                for (int j = 0; j < height_samples.Length; j++)
                {
                    Vector dir = Receiver[rec_id] - height_samples[j];
                    double dist = dir.Length();
                    double tdbl = dist / C_Sound;

                    if (dist > limit)
                    {
                        I_d.Add(dir);
                        I.Add(new double[BandCount]);
                        time.Add(tdbl);
                        continue;
                    }

                    dir.Normalize();

                    double[] W_temp = ls.DirPower(dir, height_group, j);

                    if (!mappingReceiver && tprev != 0)
                    {
                        if (((tdbl - tprev) > 0) != (t_incline < 0))
                        {
                            if (I.Count > 0)
                            {
                                Record_Line_Segment(ref time, ref I, ref I_d, rec_id);
                            }
                            t_incline *= -1;
                        }
                    }
                    tprev = tdbl;

                    double[] result = Trace_Sample(height_samples[j], dir, dist, local_trib, i_rnd.Next(), W_temp, out bool valid);
                    if (result != null)
                    {
                        Validity[rec_id] |= valid;
                        I_d.Add(dir);
                        I.Add(result);
                        time.Add(tdbl);
                    }
                } // End Sample Loop

                if (pending != null && pending.Count > 0)
                {
                    // Each worker owns one spectrum. The receiver still accumulates
                    // arrivals in sample order after all blocked samples are resolved.
                    bool[] valid = new bool[pending.Count];
                    void ApplyScreen(int index)
                    {
                        var sample = pending[index];
                        valid[index] = AttenuateScreenedLineSample(sample.Source, rec_id, screenEdges, search.Value,
                            air, local_trib, I[sample.Arrival], sample.Perimeter, sample.Blocker);
                    }

                    if (pending.Count >= 2 * screenParallelism.MaxDegreeOfParallelism)
                        Parallel.For(0, pending.Count, screenParallelism, ApplyScreen);
                    else for (int index = 0; index < pending.Count; index++) ApplyScreen(index);

                    for (int index = 0; index < pending.Count; index++)
                    {
                        if (valid[index]) Validity[rec_id] = true;
                        else I[pending[index].Arrival] = null;
                    }
                    pending.Clear();
                }

                if (time.Count > 0)
                {
                    Record_Line_Segment(ref time, ref I, ref I_d, rec_id);
                }

                time.Clear();
                I.Clear();
                I_d.Clear();
            }

            double[] Trace_Sample(Point source, Vector dir, double dist, double tributary, int rayId, double[] power, out bool valid)
            {
                valid = false;
                Ray ray = new Ray(source, dir, 0, rayId);
                while (true)
                {
                    bool hit;
                    int blocker;
                    Point intersection;
                    double hitTime;
                    if (usePolygonHit)
                    {
                        // Polygon partitions already return the nearest intersection.
                        // Use that ray result directly instead of allocating hit lists.
                        hit = Room.shoot(ray, 0, out X_Event result);
                        if (hit)
                        {
                            blocker = result.Poly_id;
                            if (result is X_Event_NH multiple)
                            {
                                intersection = multiple.P_Points[0];
                                hitTime = multiple.t_trav[0];
                            }
                            else
                            {
                                intersection = result.X_Point;
                                hitTime = result.t;
                            }
                        }
                        else
                        {
                            blocker = -1;
                            intersection = null;
                            hitTime = double.PositiveInfinity;
                        }
                    }
                    else
                    {
                        hit = Room.shoot(ray, out _, out _, out blocker, out List<Point> intersections, out List<double> hitTimes, out _);
                        intersection = hit ? intersections[0] : null;
                        hitTime = hit ? hitTimes[0] : double.PositiveInfinity;
                    }

                    if (!hit || hitTime >= dist)
                    {
                        for (int oct = 0; oct < BandCount; oct++) power[oct] *= Math.Pow(10, -.1 * air[oct] * dist) / (4 * Math.PI * dist * dist * tributary);
                        Room.AttenuatePath(power, source, Receiver[rec_id]);
                        double[] result = new double[BandCount];
                        Array.Copy(power, result, BandCount);
                        valid = true;
                        return result;
                    }
                    if (Room.IsTransmissive[blocker])
                    {
                        ray.x = intersection.x;
                        ray.y = intersection.y;
                        ray.z = intersection.z;
                        for (int oct = 0; oct < BandCount; oct++) power[oct] *= Room.TransmissionSpectrum(blocker, ThirdOctave)[oct];
                        continue;
                    }
                    if (!Screen_atten) return null;
                    ScreenPerimeter perimeter = screenPerimeters?[blocker];
                    if (pending != null) pending.Add((time.Count, source, perimeter, blocker));
                    else
                    {
                        valid = AttenuateScreenedLineSample(source, rec_id, screenEdges, search.Value, air, tributary, power, perimeter, blocker);
                        if (!valid) return null;
                    }
                    return (double[])power.Clone();
                }
            }
        }

        public bool Surface_Calculation()
        {
            //Homogeneous media only...
            SurfaceSource Ssrc = Src as SurfaceSource;
            List<Hare.Geometry.Point> R;
        
            R = new List<Hare.Geometry.Point>();
            foreach (Hare.Geometry.Point p in Receiver) R.Add(p);
            Random rnd = new Random();

            int[][] tau = new int[R.Count][]; //Rec;Curve;Sample
            double[][] dist = new double[R.Count][]; //Rec;Curve;Sample
            int[] RecT = new int[R.Count];
            Io = new double[R.Count][][];
            Dir_Rec_Pos = new float[R.Count][,,];
            Dir_Rec_Neg = new float[R.Count][,,];
            Validity = new Boolean[R.Count];

            double C_Sound = Room.Sound_speed(0);

            List<int> rndList = new List<int>();
            for (int i = 0; i < R.Count; i++)
            {
                rndList.Add(rnd.Next());
            }

            System.Threading.Semaphore S = new System.Threading.Semaphore(1, 1);

            //for (int k = 0; k < R.Count; k++)
            System.Threading.Tasks.Parallel.For(0, R.Count, k =>
            {
                Random RndGen = new Random(rndList[0]);
                tau[k] = new int[Ssrc.Samples.Length];
                dist[k] = new double[Ssrc.Samples.Length];
                Time_Pt[k] = double.MaxValue;

                for (int j = 0; j < Ssrc.Samples.Length; j++)
                {
                    Vector d = R[k] - Ssrc.Samples[j];
                    dist[k][j] = d.Length();
                    double tdbl = dist[k][j] / C_Sound;
                    tau[k][j] = (int)Math.Ceiling(tdbl * SampleFreq);
                    if (RecT[k] < tau[k][j]) RecT[k] = tau[k][j];

                    if (Time_Pt[k] > tdbl) Time_Pt[k] = tdbl;

                    d.Normalize();

                    Ray D = new Ray(Ssrc.Samples[j], d, 0, RndGen.Next());
                    double x1 = 0, x2 = 0;
                    List<double> t_in;
                    List<int> code;
                    int x3 = 0;
                    List<Hare.Geometry.Point> x4;
                    if (Room.shoot(D, out x1, out x2, out x3, out x4, out t_in, out code))
                    {
                        if (t_in[0] >= dist[k][j]) Validity[k] = true; ;
                    }
                    else
                    {
                        Validity[k] = true;
                    }
                }
            });

            for (int rec_id = 0; rec_id < R.Count; rec_id++)
            {
                Io[rec_id] = new double[BandCount][];
                Dir_Rec_Pos[rec_id] = new float[BandCount, RecT[rec_id] + 1, 3];
                Dir_Rec_Neg[rec_id] = new float[BandCount, RecT[rec_id] + 1, 3];
                for (int oct = 0; oct < BandCount; oct++)
                {
                    Io[rec_id][oct] = new double[RecT[rec_id] + 1];
                }
                for (int j = 0; j < tau[rec_id].Length; j++)
                {
                    double[] Io_t = new double[BandCount];

                    for (int oct = 0; oct < BandCount; oct++)
                    {
                        Io_t[oct] = Math.Pow(10, Ssrc.DomainLevel[oct] / 10) * 1E-12 * Math.Exp(-0.2302 * Room.Attenuation(0, ThirdOctave)[oct] * dist[rec_id][j]) / (4 * Math.PI * dist[rec_id][j] * dist[rec_id][j]) / Ssrc.Samples.Length;
                    }
                    Room.AttenuatePath(Io_t, Ssrc.Samples[j], R[rec_id]);
                    for (int oct = 0; oct < BandCount; oct++)
                    {
                        Io[rec_id][oct][tau[rec_id][j]] += Io_t[oct];
                        Vector direction = R[rec_id] - Ssrc.Samples[j];
                        direction.Normalize();
                        Dir_Rec_Pos[rec_id][oct, tau[rec_id][j], 0] += (float)(Math.Max(0, direction.dx) * Io_t[oct]);
                        Dir_Rec_Pos[rec_id][oct, tau[rec_id][j], 1] += (float)(Math.Max(0, direction.dy) * Io_t[oct]);
                        Dir_Rec_Pos[rec_id][oct, tau[rec_id][j], 2] += (float)(Math.Max(0, direction.dz) * Io_t[oct]);
                        Dir_Rec_Neg[rec_id][oct, tau[rec_id][j], 0] += (float)(Math.Min(0, direction.dx) * Io_t[oct]);
                        Dir_Rec_Neg[rec_id][oct, tau[rec_id][j], 1] += (float)(Math.Min(0, direction.dy) * Io_t[oct]);
                        Dir_Rec_Neg[rec_id][oct, tau[rec_id][j], 2] += (float)(Math.Min(0, direction.dz) * Io_t[oct]);
                    }
                }
            }
            return true;
        }
    }
}
