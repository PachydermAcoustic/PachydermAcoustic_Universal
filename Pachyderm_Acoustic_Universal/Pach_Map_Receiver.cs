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
using Hare.Geometry;
using Pachyderm_Acoustic.Environment;
using Pachyderm_Acoustic.Utilities;
using System.Linq;
using MathNet.Numerics;
using System.Collections.ObjectModel;

namespace Pachyderm_Acoustic
{
    /// <summary>
    /// A receiver model which optimizes for very large numbers of receivers, as exist in mapping simulations.
    /// </summary>
    [Serializable]
    public class PachMapReceiver : Receiver_Bank
    {
        public Hare.Geometry.Topology Map_Mesh;
        public AABB OBox;
        public int VoxelCtX, VoxelCtY, VoxelCtZ;
        public AABB[,,] Voxels;
        public List<int>[,,] Voxel_Inv;
        public Hare.Geometry.Vector BoxDims;
        public Hare.Geometry.Point BoxDims_Inv;
        public Hare.Geometry.Point VoxelDims;
        public Hare.Geometry.Point VoxelDims_Inv;
        public double increment;
        public bool Z_Displacement;
        public bool Directional;
        public bool Rec_Vertex;
        public bool Mesh_Offset;
        public bool Time1Pt;
        public Hare.Geometry.Point Src;
        Scene _Sc;
        internal Point[] Deterministic_Centers { get; set; }

        /// <summary>
        /// Use this constructor when reading in a file.
        /// </summary>
        public PachMapReceiver()
        {

        }

        /// <summary>
        /// General use constructor. Use this prior to starting a mapping calculation. It works seamlessly with ray-tracing operations.
        /// </summary>
        public PachMapReceiver(Hare.Geometry.Topology Map_MeshIn, Source Src_Pt, int SampleRate_in, double Increment_in, Scene Sc, double Cutoff_time, bool Time1Pt, bool Z_displacementIn, bool DirectionalIn, bool RecOnVertex, bool Offset_Mesh)
            : this(Map_MeshIn, Src_Pt, SampleRate_in, Increment_in, Sc, Cutoff_time, Time1Pt, Z_displacementIn, DirectionalIn, RecOnVertex, Offset_Mesh,
                Z_displacementIn ? Increment_in * .5 : RecOnVertex ? Increment_in : 1, null, Increment_in * .5)
        {
        }

        /// <summary>
        /// Builds a mapping bank with separate mesh spacing, receiver radius, and displacement distances in meters.
        /// A null deterministic distance uses the ray receiver centers for direct sound and image sources.
        /// </summary>
        public PachMapReceiver(Hare.Geometry.Topology Map_MeshIn, Source Src_Pt, int SampleRate_in, double Increment_in, Scene Sc, double Cutoff_time, bool Time1Pt, bool Z_displacementIn, bool DirectionalIn, bool RecOnVertex, bool Offset_Mesh, double Receiver_Distance, double? Deterministic_Distance, double Receiver_Radius)
        {
            if (!double.IsFinite(Receiver_Radius) || Receiver_Radius <= 0)
                throw new ArgumentOutOfRangeException(nameof(Receiver_Radius));

            Map_Mesh = Map_MeshIn;
            Fill_in(Src_Pt, SampleRate_in, Increment_in, Sc, Cutoff_time, Time1Pt, Z_displacementIn, DirectionalIn, RecOnVertex, Offset_Mesh);
            Point[] centers = Receiver_Centers(Map_Mesh, Rec_Vertex, Z_Displacement, Receiver_Distance);
            if (Deterministic_Distance.HasValue && Deterministic_Distance.Value != Receiver_Distance)
                Deterministic_Centers = Receiver_Centers(Map_Mesh, Rec_Vertex, Z_Displacement, Deterministic_Distance.Value);

            if (!Z_Displacement && Mesh_Offset) Offset_Map_Mesh(Map_Mesh, increment);
            Partition(Src_Pt, centers, Receiver_Radius);
        }

        public override Receiver_Bank Duplicate(Source Src, Scene Room)
        {
            PachMapReceiver copy = new PachMapReceiver { Map_Mesh = Map_Mesh, Deterministic_Centers = Deterministic_Centers };
            copy.Fill_in(Src, SampleRate, increment, Room, CutOffTime, Time1Pt, Z_Displacement, Directional, Rec_Vertex, Mesh_Offset);
            copy.Partition(Src, Rec_List.Select(receiver => new Point(receiver.Origin.x, receiver.Origin.y, receiver.Origin.z)).ToArray(), Rec_List[0].Radius);
            return copy;
        }

        /// <summary>
        /// Returns the displaced centers of the original mesh vertices or faces, in receiver order.
        /// </summary>
        public static Point[] Receiver_Centers(Topology mesh, bool onVertices, bool zDisplacement, double distance)
        {
            return Receiver_Centers(mesh, onVertices, zDisplacement, distance, null);
        }

        /// <summary>
        /// Returns displaced centers for the requested receiver indices, in the supplied order.
        /// A null index list uses every receiver in mesh order.
        /// </summary>
        public static Point[] Receiver_Centers(Topology mesh, bool onVertices, bool zDisplacement, double distance, IReadOnlyList<int> receiverIndices)
        {
            if (!double.IsFinite(distance) || distance < 0) throw new ArgumentOutOfRangeException(nameof(distance));

            Point[] centers = new Point[receiverIndices?.Count ?? (onVertices ? mesh.Vertex_Count : mesh.Polygon_Count)];
            Vector zOffset = new Vector(0, 0, distance);
            for (int receiver = 0; receiver < centers.Length; receiver++)
            {
                int i = receiverIndices == null ? receiver : receiverIndices[receiver];
                Point center;
                if (onVertices)
                {
                    center = mesh[i];
                }
                else
                {
                    center = mesh[i, 0] + mesh[i, 1] + mesh[i, 2];
                    if (mesh.Polys[i].VertextCT == 4) center = (center + mesh[i, 3]) / 4;
                    else center /= 3;
                }

                Vector offset = zDisplacement || distance == 0 ? zOffset : (onVertices ? mesh.Vertex_Normals[i] : mesh.Normal(i)) * distance;
                centers[receiver] = center + offset;
            }

            return centers;
        }

        /// <summary>Enumerates receivers connected through mesh edges.</summary>
        public static IEnumerable<int> Receiver_Neighbors(Topology mesh, bool onVertices, int index)
        {
            if (onVertices)
            {
                var vertex = (Vertex)mesh[index];
                foreach (var polygon in vertex.Polys)
                    foreach (var edge in polygon.Edges)
                    {
                        if (edge.a.index == index && edge.b.index != index) yield return edge.b.index;
                        else if (edge.b.index == index && edge.a.index != index) yield return edge.a.index;
                    }
            }
            else
            {
                foreach (var edge in mesh.Polys[index].Edges)
                    foreach (var polygon in edge.Polys)
                        if (polygon.Poly_ID != index) yield return polygon.Poly_ID;
            }
        }

        public static void Offset_Map_Mesh(Topology mesh, double increment)
        {
            for (int i = 0; i < mesh.Vertex_Count; i++)
            {
                Vector offset = mesh.Vertex_Normals[i] * increment;
                mesh[i].x += offset.dx;
                mesh[i].y += offset.dy;
                mesh[i].z += offset.dz;
            }
        }

        private void Fill_in(Source Src_Pt, int SampleRate_in, double Increment_in, Scene Sc, double Cutoff_time, bool Time_1Pt, bool Z_displacementIn, bool DirectionalIn, bool RecOnVertex, bool Offset_Mesh)
        {
            _Sc = Sc;
            SWL = Src_Pt.SWL();
            Third_Oct = Src_Pt.ThirdOctave;
            Oct_choice = Enumerable.Range(0, Third_Oct ? 24 : 8).ToArray();
            Src = Src_Pt.Origin;
            SrcType = Src_Pt.Type();
            CutOffTime = Cutoff_time;
            SampleRate = SampleRate_in;
            increment = Increment_in;
            Rec_Vertex = RecOnVertex;
            Mesh_Offset = Offset_Mesh;
            Z_Displacement = Z_displacementIn;
            Directional = DirectionalIn;
            Time1Pt = Time_1Pt;

            SampleCT = Time1Pt ? 1 : (int)Math.Floor(CutOffTime * SampleRate / 1000);
            Max = new Hare.Geometry.Point(Double.NegativeInfinity, Double.NegativeInfinity, Double.NegativeInfinity);
            Min = new Hare.Geometry.Point(Double.PositiveInfinity, Double.PositiveInfinity, Double.PositiveInfinity);
            Rec_List = Rec_Vertex ? new Map_Receiver[Map_Mesh.Vertex_Count] : new Map_Receiver[Map_Mesh.Polygon_Count];
        }
        private void Partition(Source Src_Pt, Point[] centers, double radius)
        {
            int processorCt = System.Environment.ProcessorCount;
            for (int i = 0; i < centers.Length; i++)
            {
                Point p = centers[i];
                Rec_List[i] = _Sc.Foliage == null
                    ? new Map_Receiver(radius * 2, i, p, Src_Pt, _Sc.Sound_speed(p), _Sc.Rho(p), _Sc.Attenuation(p, Third_Oct), SampleRate, CutOffTime, no_of_boxes, Time1Pt, Directional)
                    : new Foliage_Map_Receiver(radius * 2, i, p, Src_Pt, _Sc.Sound_speed(p), _Sc.Rho(p), _Sc.Attenuation(p, Third_Oct), SampleRate, CutOffTime, no_of_boxes, Time1Pt, Directional);

                Max.x = Math.Max(Max.x, p.x + radius);
                Max.y = Math.Max(Max.y, p.y + radius);
                Max.z = Math.Max(Max.z, p.z + radius);
                Min.x = Math.Min(Min.x, p.x - radius);
                Min.y = Math.Min(Min.y, p.y - radius);
                Min.z = Math.Min(Min.z, p.z - radius);
            }
            OBox = new AABB(Min, Max);

            //Divide the Min and Max into separate sub-voxels...
            double voxelScale = Math.Max(increment, radius * 2);
            VoxelCtX = (int)Math.Ceiling((OBox.Max_PT.x - OBox.Min_PT.x) / (voxelScale * 4));
            VoxelCtY = (int)Math.Ceiling((OBox.Max_PT.y - OBox.Min_PT.y) / (voxelScale * 4));
            VoxelCtZ = (int)Math.Ceiling((OBox.Max_PT.z - OBox.Min_PT.z) / (voxelScale * 2.5));

            Voxels = new AABB[VoxelCtX, VoxelCtY, VoxelCtZ];
            Voxel_Inv = new List<int>[VoxelCtX, VoxelCtY, VoxelCtZ];

            BoxDims = (Max - Min);
            VoxelDims = new Hare.Geometry.Point(BoxDims.dx / VoxelCtX, BoxDims.dy / VoxelCtY, BoxDims.dz / VoxelCtZ);
            VoxelDims_Inv = new Hare.Geometry.Point(1 / VoxelDims.x, 1 / VoxelDims.y, 1 / VoxelDims.z);
            BoxDims_Inv = new Hare.Geometry.Point(1 / BoxDims.dx, 1 / BoxDims.dy, 1 / BoxDims.dz);

            // 1. Initialize the grid (Parallel over Voxels)
            // This is fast and contention-free because each index is unique.
            int totalXY = VoxelCtX * VoxelCtY;
            System.Threading.Tasks.Parallel.For(0, totalXY, idx =>
            {
                int x = idx / VoxelCtY;
                int y = idx % VoxelCtY;

                for (int z = 0; z < VoxelCtZ; z++)
                {
                    Voxel_Inv[x, y, z] = new List<int>();

                    // Calculate bounds for the voxel
                    double minX = (x * VoxelDims.x) + OBox.Min_PT.x;
                    double minY = (y * VoxelDims.y) + OBox.Min_PT.y;
                    double minZ = (z * VoxelDims.z) + OBox.Min_PT.z;
                    double maxX = ((x + 1) * VoxelDims.x) + OBox.Min_PT.x;
                    double maxY = ((y + 1) * VoxelDims.y) + OBox.Min_PT.y;
                    double maxZ = ((z + 1) * VoxelDims.z) + OBox.Min_PT.z;

                    Voxels[x, y, z] = new AABB(new Point(minX, minY, minZ), new Point(maxX, maxY, maxZ));
                }
            });

            // 2. Populate the grid (Parallel over Receivers)
            // Instead of checking every receiver for every voxel, we calculate exactly 
            // which voxels each receiver touches.
            System.Threading.Tasks.Parallel.For(0, Rec_List.Length, i =>
            {
                var rec = Rec_List[i];
                var origin = rec.Origin;
                double r = rec.Radius;
                double r2 = rec.Radius2;

                // Calculate voxel index range ensuring we cover the full sphere radius
                int minX = (int)Math.Floor((origin.x - r - OBox.Min_PT.x) * VoxelDims_Inv.x);
                int maxX = (int)Math.Floor((origin.x + r - OBox.Min_PT.x) * VoxelDims_Inv.x);
                int minY = (int)Math.Floor((origin.y - r - OBox.Min_PT.y) * VoxelDims_Inv.y);
                int maxY = (int)Math.Floor((origin.y + r - OBox.Min_PT.y) * VoxelDims_Inv.y);
                int minZ = (int)Math.Floor((origin.z - r - OBox.Min_PT.z) * VoxelDims_Inv.z);
                int maxZ = (int)Math.Floor((origin.z + r - OBox.Min_PT.z) * VoxelDims_Inv.z);

                // Clamp to grid boundaries
                minX = Math.Max(0, minX); maxX = Math.Min(VoxelCtX - 1, maxX);
                minY = Math.Max(0, minY); maxY = Math.Min(VoxelCtY - 1, maxY);
                minZ = Math.Max(0, minZ); maxZ = Math.Min(VoxelCtZ - 1, maxZ);

                // Iterate only the relevant neighborhood
                for (int x = minX; x <= maxX; x++)
                {
                    for (int y = minY; y <= maxY; y++)
                    {
                        for (int z = minZ; z <= maxZ; z++)
                        {
                            // Precise sphere-AABB intersection test optimized (no allocations)
                            var box = Voxels[x, y, z];
                            double dx = Math.Max(box.Min_PT.x - origin.x, Math.Max(0, origin.x - box.Max_PT.x));
                            double dy = Math.Max(box.Min_PT.y - origin.y, Math.Max(0, origin.y - box.Max_PT.y));
                            double dz = Math.Max(box.Min_PT.z - origin.z, Math.Max(0, origin.z - box.Max_PT.z));

                            if (dx * dx + dy * dy + dz * dz < r2)
                            {
                                // Lock is required here, but contention is low because
                                // receivers are typically spread out across the grid.
                                lock (Voxel_Inv[x, y, z])
                                {
                                    Voxel_Inv[x, y, z].Add(i);
                                }
                            }
                        }
                    }
                }
            });
        }

        /// <summary>
        /// Adds the direct sound to the collection of histograms.
        /// </summary>
        /// <param name="D">a completed direct sound simulation</param>
        /// <param name="S">the source object</param>
        public void AddDirect(Direct_Sound D, Source S)
        {
            for (int i = 0; i < Rec_List.Length; i++)
            {
                int tsample = 0;// (int)Math.Floor(D.Time(i) / SampleRate);
                for (int oct = 0; oct < D.BandCount; oct++)
                {
                    int length = D.Io[i][oct].Length;
                    for (int s = 0; s < length; s++)
                    {
                        if (s < Rec_List[i].Recs.SampleCT && (D.Validity[i] || D.Screen_atten))
                        {
                            double directEnergy = D.EnergyValue(oct, s, i);
                            Vector positive = new Vector(D.Dir_Rec_Pos[i][oct, s, 0], D.Dir_Rec_Pos[i][oct, s, 1], D.Dir_Rec_Pos[i][oct, s, 2]);
                            Vector negative = new Vector(D.Dir_Rec_Neg[i][oct, s, 0], D.Dir_Rec_Neg[i][oct, s, 1], D.Dir_Rec_Neg[i][oct, s, 2]);
                            Rec_List[i].Combine_Sample(s - tsample, directEnergy, Math.Sqrt(Math.Max(0, directEnergy) * D.Rho_C[i]), positive, negative, oct);
                        }
                    }
                }
            }
        }

        /// <summary>
        /// Adds direct sound and specular image paths on the map's direct-relative time axis.
        /// Speaker paths interfere before energy is recorded; other paths add independently.
        /// </summary>
        public void AddDirect(Direct_Sound D, Source S, ImageSourceData images)
        {
            if (images == null)
            {
                AddDirect(D, S);
                return;
            }
            if (!D.CoherentSpeakers) AddDirect(D, S);
            Direct_Sound[] direct = { D };
            ImageSourceData[] reflections = { images };
            Receiver_Bank[] rays = { null };
            for (int receiver = 0; receiver < Rec_List.Length; receiver++)
            {
                for (int band = 0; band < D.BandCount; band++)
                {
                    if (D.CoherentSpeakers)
                    {
                        int count = (int)(CutOffTime * 0.001 * SampleRate);
                        Vector[] positive = Directional ? new Vector[count] : null;
                        Vector[] negative = Directional ? new Vector[count] : null;
                        if (Directional) for (int sample = 0; sample < count; sample++) { positive[sample] = new Vector(); negative[sample] = new Vector(); }
                        double[] energy = Utilities.IR_Construction.ETCurve(direct, reflections, rays, CutOffTime, SampleRate, band, receiver, 0, true, positive, negative);
                        for (int sample = 0; sample < Math.Min(count, energy.Length); sample++)
                        {
                            int index = Time1Pt ? 0 : sample;
                            if (index >= Rec_List[receiver].Recs.SampleCT) break;
                            Rec_List[receiver].Combine_Sample(index, energy[sample], Math.Sqrt(Math.Max(0, energy[sample]) * D.Rho_C[receiver]), Directional ? positive[sample] : new Vector(), Directional ? negative[sample] : new Vector(), band);
                        }
                    }
                    else
                    {
                        int origin = (int)Math.Floor(D.Time(receiver) * SampleRate);
                        foreach (Deterministic_Reflection path in images.Paths[receiver])
                        {
                            int start = path.FilterSample(SampleRate) - origin;
                            double[] energy = path.Energy(band, SampleRate);
                            double[][] channels = Directional && path is Compound_Path compound ? Enumerable.Range(1, 6).Select(dimension => compound.Energy(band, SampleRate, dimension)).ToArray() : null;
                            Vector[] directions = Directional && channels == null ? path.Dir_Energy(band) : null;
                            for (int sample = Math.Max(0, -start); sample < energy.Length && start + sample < CutOffTime * 0.001 * SampleRate; sample++)
                            {
                                int index = Time1Pt ? 0 : start + sample;
                                if (index >= Rec_List[receiver].Recs.SampleCT) break;
                                Vector arrival = directions == null ? new Vector() : directions[sample] * -1;
                                Vector positive = channels == null ? new Vector(Math.Max(0, arrival.dx), Math.Max(0, arrival.dy), Math.Max(0, arrival.dz)) : new Vector(channels[0][sample], channels[2][sample], channels[4][sample]);
                                Vector negative = channels == null ? new Vector(Math.Min(0, arrival.dx), Math.Min(0, arrival.dy), Math.Min(0, arrival.dz)) : new Vector(-channels[1][sample], -channels[3][sample], -channels[5][sample]);
                                Rec_List[receiver].Combine_Sample(index, energy[sample], Math.Sqrt(Math.Max(0, energy[sample]) * D.Rho_C[receiver]), positive, negative, band);
                            }
                        }
                    }
                }
            }
        }

        /// <summary>
        /// Checks receivers for intersections with a Broadband Ray (specular only). Records detections. Use after shooting a ray, but before adding the distance of ray travel to the total of distance traveled.
        /// </summary>
        /// <param name="R">a broadband ray.</param>
        /// <param name="Sumlength">the length of the ray before detection. Adds on the distance from the last reflection to the receiver.</param>
        /// <param name="EndPt">The point of the d</param>
        /// <param name="X">The current voxel index 'X'</param>
        /// <param name="Y">The current voxel index 'Y'</param>
        /// <param name="Z">The current voxel index 'Z'</param>
        private void CheckReceivers_Broadband(BroadRay R, Hare.Geometry.Point EndPt, uint boxid, int X, int Y, int Z)
        {
            for (int i = 0; i < Voxel_Inv[X, Y, Z].Count; i++)
            {
                if (!(Rec_List[Voxel_Inv[X, Y, Z][i]].Ray_ID[boxid] == R.Ray_ID))
                {
                    Rec_List[Voxel_Inv[X, Y, Z][i]].CheckBroadbandRay(R, EndPt);
                    //    //Debug Code
                    //    ///////////////////////////////////////////////////////////////////
                    //    //OnSphere sphere = new OnSphere(Rec_List[Voxel_Inv[X, Y, Z][i]].Origin,Rec_List[Voxel_Inv[X, Y, Z][i]].Radius);
                    //    //OnRevSurface sphere_srf = sphere.RevSurfaceForm();
                    //    //MRhinoSurfaceObject sphere_obj = new MRhinoSurfaceObject();
                    //    //sphere_obj.SetSurface(sphere_srf);
                    //    //RhUtil.RhinoApp().ActiveDoc().AddObject(sphere_obj);
                    //    ///////////////////////////////////////////////////////////////////
                    //}
                    Rec_List[Voxel_Inv[X, Y, Z][i]].Ray_ID[boxid] = R.Ray_ID;
                }
            }
        }

        /// <summary>
        /// Checks receivers for intersections with a single octave ray (specular only). Records detections. Use after shooting a ray, but before adding the distance of ray travel to the total of distance traveled.
        /// </summary>
        /// <param name="R">a single octave ray.</param>
        /// <param name="Sumlength">the length of the ray before detection. Adds on the distance from the last reflection to the receiver.</param>
        /// <param name="EndPt">The point of the d</param>
        /// <param name="X">The current voxel index 'X'</param>
        /// <param name="Y">The current voxel index 'Y'</param>
        /// <param name="Z">The current voxel index 'Z'</param>
        private void CheckReceivers_Octave(OctaveRay R, Hare.Geometry.Point EndPt, uint boxid, int X, int Y, int Z)
        {
            //PachTools.AddBox(Voxels[X, Y, 0].Min(), Voxels[X, Y, 0].Max());//Debug tool...
            for (int i = 0; i < Voxel_Inv[X, Y, Z].Count; i++)
            {
                if (!(Rec_List[Voxel_Inv[X, Y, Z][i]].Ray_ID[boxid] == R.Ray_ID))
                {
                    Rec_List[Voxel_Inv[X, Y, Z][i]].CheckRay(R, EndPt);
                    //    //Debug Code
                    //    ///////////////////////////////////////////////////////////////////
                    //    //OnSphere sphere = new OnSphere(Rec_List[Voxel_Inv[X, Y, Z][i]].Origin,Rec_List[Voxel_Inv[X, Y, Z][i]].Radius);
                    //    //OnRevSurface sphere_srf = sphere.RevSurfaceForm();
                    //    //MRhinoSurfaceObject sphere_obj = new MRhinoSurfaceObject();
                    //    //sphere_obj.SetSurface(sphere_srf);
                    //    //RhUtil.RhinoApp().ActiveDoc().AddObject(sphere_obj);
                    //    ///////////////////////////////////////////////////////////////////
                    //}
                    Rec_List[Voxel_Inv[X, Y, Z][i]].Ray_ID[boxid] = R.Ray_ID;
                }
            }
        }

        /// <summary>
        /// Create an integrated sound pressure level map based on the receiver positions extracted from the audience map surfaces.
        /// </summary>
        /// <param name="SPL_Bounds">The boundaries of SPL domain to be used.</param>
        /// <param name="T_Bounds">Time boundaries in milliseconds, or null for the full stored response.</param>
        /// <param name="c">The Color Scale.</param>
        /// <param name="Octave">The octave band to plot...</param>
        /// <param name="SrcID">The IDs of the sources.</param>
        /// <erturns>On Mesh with color assignments matching the input parameters and output variables.</returns>
        public static double[] Get_SPL_Map(PachMapReceiver[] Rec_List, double[] T_Bounds, int Octave, List<int> SrcID, bool Coherent_Superposition, bool ZeroAtDirect, double[] mod = null)
        {
            return Get_SPL_Values(Rec_List, T_Bounds, Octave, SrcID, Coherent_Superposition, ZeroAtDirect, mod, null);
        }

        /// <summary>Returns the stored frequency bands at a map location, using normalized receiver weights on linear energy.</summary>
        public static double[] Get_SPL_Spectrum(PachMapReceiver[] Rec_List, double[] T_Bounds, List<int> SrcID, bool Coherent_Superposition, bool ZeroAtDirect, IReadOnlyDictionary<int, double> receiverWeights)
        {
            return Get_SPL_Spectrum(Rec_List, T_Bounds, SrcID, Coherent_Superposition, ZeroAtDirect, receiverWeights, null);
        }

        public static double[] Get_SPL_Spectrum(PachMapReceiver[] Rec_List, double[] T_Bounds, List<int> SrcID, bool Coherent_Superposition, bool ZeroAtDirect, IReadOnlyDictionary<int, double> receiverWeights, double[] mod)
        {
            return Get_SPL_Values(Rec_List, T_Bounds, null, SrcID, Coherent_Superposition, ZeroAtDirect, mod, receiverWeights);
        }

        private static double[] Get_SPL_Values(PachMapReceiver[] Rec_List, double[] T_Bounds, int? Octave, List<int> SrcID, bool Coherent_Superposition, bool ZeroAtDirect, double[] mod, IReadOnlyDictionary<int, double> receiverWeights)
        {
            //T in ms.
            //Calculate SPL values...

            mod = mod == null ? new double[SrcID.Max() + 1] : (double[])mod.Clone();

            for(int i = 0; i < mod.Length; i++)
            {
                mod[i] = Math.Pow(10, mod[i] / 10);
            }

            bool thirdOctave = Rec_List[0].Third_Oct;
            int bands = thirdOctave ? 24 : 8;
            bool summed = Rec_List[0].SampleCT == 1;
            bool fullResponse = T_Bounds == null || summed;
            bool coherent = Coherent_Superposition && !summed;
            int rate = coherent ? 44100 : Rec_List[0].SampleRate;
            int T_Max = fullResponse ? int.MaxValue : (int)Math.Floor(T_Bounds.Max() * (double)rate / 1000.0);
            int T_Min = fullResponse ? 0 : Math.Max(0, (int)Math.Floor(T_Bounds.Min() * (double)rate / 1000.0));

            if (Octave.HasValue)
            {
                double[] values = new double[Rec_List[0].Rec_List.Length];
                for (int i = 0; i < values.Length; i++)
                {
                    double[] pressure = Receiver_Pressure(i, out int zero);
                    values[i] = Level(Integrated_Energy(i, Octave.Value, pressure, zero));
                }
                return values;
            }

            double[] spectrum = new double[bands];
            foreach (var receiver in receiverWeights)
            {
                if (receiver.Value == 0) continue;
                double[] pressure = Receiver_Pressure(receiver.Key, out int zero);
                for (int band = 0; band < bands; band++)
                    spectrum[band] += receiver.Value * Integrated_Energy(receiver.Key, band, pressure, zero);
            }
            for (int band = 0; band < bands; band++) spectrum[band] = Level(spectrum[band]);
            return spectrum;

            double Level(double energy) => coherent ? 10 * Math.Log10(energy / 1E-12) : AcousticalMath.SPL_Intensity(energy);

            double[] Receiver_Pressure(int i, out int zero)
            {
                zero = 0;
                if (ZeroAtDirect && !fullResponse)
                {
                    double direct = SrcID.Min(source => ((Map_Receiver)Rec_List[source].Rec_List[i]).Direct_Time);
                    zero = (int)Math.Floor(direct * rate);
                }
                return coherent ? Get_Map_Pressure(Rec_List, SrcID, i, mod, fullResponse ? null : zero, true) : null;
            }

            double Integrated_Energy(int i, int band, double[] pressure, int zero)
            {
                double E_Sum = 0;
                if (coherent)
                {
                    double[] hist;
                    if (band < bands)
                    {
                        hist = thirdOctave ? Audio.Pach_SP.FIR_Third_Bandpass(pressure, band, rate, 0) : Audio.Pach_SP.FIR_Bandpass(pressure, band, rate, 0);
                    }
                    else
                    {
                        hist = new double[pressure.Length];
                        for (int oct = 0; oct < bands; oct++)
                        {
                            double[] histtemp = thirdOctave ? Audio.Pach_SP.FIR_Third_Bandpass(pressure, oct, rate, 0) : Audio.Pach_SP.FIR_Bandpass(pressure, oct, rate, 0);
                            for (int j = 0; j < histtemp.Length; j++) hist[j] += histtemp[j];
                        }
                    }

                    for (int t = T_Min; t < Math.Min(T_Max, hist.Length); t++) E_Sum += hist[t] * hist[t];
                    E_Sum /= Rec_List[0].Rec_List[i].Rho_C;
                }
                else
                {
                    foreach (int S_ID in SrcID)
                    {
                        var map = Rec_List[S_ID];
                        double[] hist = fullResponse ? map.Rec_List[i].GetEnergyHistogram(band) : map.GetEnergyHistogram(band, map.delay_ms, i);
                        int arrival = fullResponse ? 0 : (int)(((Map_Receiver)map.Rec_List[i]).Direct_Time * rate) - zero;
                        for (int t = Math.Max(0, T_Min - arrival); t < Math.Min(hist.Length, T_Max - arrival); t++)
                            E_Sum += hist[t] * mod[S_ID];
                    }
                }
                return E_Sum;
            }
        }

        public static List<List<Hare.Geometry.Point>> BuildContours(PachMapReceiver[] recList, double[] scalarValues, double[] levels)
        {
            if (recList == null || recList.Length == 0 || scalarValues == null || scalarValues.Length == 0 || levels == null || levels.Length == 0)
            {
                return new List<List<Hare.Geometry.Point>>();
            }

            PachMapReceiver first = recList[0];
            var topo = first.MapMesh();
            bool recVertex = first.Rec_Vertex;

            double[] vertexValues = new double[topo.Vertex_Count];
            if (recVertex)
            {
                if (scalarValues.Length != topo.Vertex_Count) return new List<List<Hare.Geometry.Point>>();
                Array.Copy(scalarValues, vertexValues, scalarValues.Length);
            }
            else
            {
                double[] sum = new double[topo.Vertex_Count];
                int[] count = new int[topo.Vertex_Count];
                for (int fi = 0; fi < topo.Polys.Count; fi++)
                {
                    double val = scalarValues[fi];
                    int vct = topo.Polys[fi].VertextCT;
                    for (int k = 0; k < vct; k++)
                    {
                        int vi = topo.Polys[fi].Points[k].index;
                        sum[vi] += val;
                        count[vi]++;
                    }
                }
                for (int i = 0; i < topo.Vertex_Count; i++)
                {
                    vertexValues[i] = count[i] > 0 ? sum[i] / count[i] : 0;
                }
            }

            List<(int a, int b, int c)> tris = new List<(int a, int b, int c)>(topo.Polys.Count * 2);
            for (int fi = 0; fi < topo.Polys.Count; fi++)
            {
                var poly = topo.Polys[fi];
                if (poly.VertextCT == 3)
                {
                    tris.Add((poly.Points[0].index, poly.Points[1].index, poly.Points[2].index));
                }
                else if (poly.VertextCT == 4)
                {
                    tris.Add((poly.Points[0].index, poly.Points[1].index, poly.Points[2].index));
                    tris.Add((poly.Points[0].index, poly.Points[2].index, poly.Points[3].index));
                }
            }

            var allContours = new List<List<Hare.Geometry.Point>>();
            foreach (double level in levels)
            {
                List<(Hare.Geometry.Point a, Hare.Geometry.Point b)> segs = new List<(Hare.Geometry.Point a, Hare.Geometry.Point b)>();

                foreach (var tri in tris)
                {
                    int ia = tri.a; int ib = tri.b; int ic = tri.c;
                    double sa = vertexValues[ia];
                    double sb = vertexValues[ib];
                    double sc = vertexValues[ic];

                    Hare.Geometry.Point pa = topo[ia];
                    Hare.Geometry.Point pb = topo[ib];
                    Hare.Geometry.Point pc = topo[ic];

                    Hare.Geometry.Point[] hits = new Hare.Geometry.Point[3];
                   int h = 0;

                    void addHit(Hare.Geometry.Point p) { hits[h++] = p; }

                    bool Cross(double s0, double s1, double iso, out double t)
                    {
                        double d0 = s0 - iso;
                        double d1 = s1 - iso;
                        if (d0 == 0 && d1 == 0) { t = 0; return false; }
                        if (d0 * d1 > 0) { t = 0; return false; }
                        t = d0 / (d0 - d1);
                        return true;
                    }

                    if (Cross(sa, sb, level, out double t01)) addHit(Interp(pa, pb, t01));
                    if (Cross(sb, sc, level, out double t12)) addHit(Interp(pb, pc, t12));
                    if (Cross(sc, sa, level, out double t20)) addHit(Interp(pc, pa, t20));

                    if (h == 2)
                    {
                        segs.Add((hits[0], hits[1]));
                    }
                }

                List<List<Hare.Geometry.Point>> polylines = StitchSegments(segs, 1e-6);
                allContours.AddRange(polylines);
            }

            return allContours;
        }

        private static Hare.Geometry.Point Interp(Hare.Geometry.Point a, Hare.Geometry.Point b, double t)
        {
            return new Hare.Geometry.Point(
                a.x + (b.x - a.x) * t,
                a.y + (b.y - a.y) * t,
                a.z + (b.z - a.z) * t);
        }

        private static List<List<Hare.Geometry.Point>> StitchSegments(List<(Hare.Geometry.Point a, Hare.Geometry.Point b)> segs, double tol)
        {
            List<List<Hare.Geometry.Point>> result = new List<List<Hare.Geometry.Point>>();
            if (segs == null || segs.Count == 0) return result;

            double tol2 = tol * tol;
            var remaining = new List<(Hare.Geometry.Point a, Hare.Geometry.Point b)>(segs);

            bool Same(Hare.Geometry.Point p, Hare.Geometry.Point q) =>
                Hare.Geometry.Hare_math.Dot(p.x - q.x, p.y - q.y, p.z - q.z, p.x - q.x, p.y - q.y, p.z - q.z) <= tol2;

            while (remaining.Count > 0)
            {
                var seg = remaining[remaining.Count - 1];
                remaining.RemoveAt(remaining.Count - 1);

                List<Hare.Geometry.Point> poly = new List<Hare.Geometry.Point> { seg.a, seg.b };

                bool extended;
                do
                {
                    extended = false;
                    for (int i = remaining.Count - 1; i >= 0; i--)
                    {
                        var s = remaining[i];
                        Hare.Geometry.Point head = poly[poly.Count - 1];
                        Hare.Geometry.Point tail = poly[0];

                        if (Same(s.a, head))
                        {
                            poly.Add(s.b);
                            remaining.RemoveAt(i);
                            extended = true;
                        }
                        else if (Same(s.b, head))
                        {
                            poly.Add(s.a);
                            remaining.RemoveAt(i);
                            extended = true;
                        }
                        else if (Same(s.a, tail))
                        {
                            poly.Insert(0, s.b);
                            remaining.RemoveAt(i);
                            extended = true;
                        }
                        else if (Same(s.b, tail))
                        {
                            poly.Insert(0, s.a);
                            remaining.RemoveAt(i);
                            extended = true;
                        }
                    }
                } while (extended);

                result.Add(poly);
            }

            return result;
        }

        /// <summary>
        /// Create an integrated sound pressure level map based on the receiver positions extracted from the audience map surfaces.
        /// </summary>
        /// <param name="SPL_Bounds">The boundaries of SPL domain to be used.</param>
        /// <param name="T_Bounds">Time boundaries in milliseconds, or null for the full stored response.</param>
        /// <param name="c">The Color Scale.</param>
        /// <param name="Octave">The octave band to plot...</param>
        /// <param name="SrcID">The IDs of the sources.</param>
        /// <returns>On Mesh with color assignments matching the input parameters and output variables.</returns>
        public static double[] Get_SPLA_Map(PachMapReceiver[] Rec_List, double[] T_Bounds, List<int> SrcID, bool Coherent_Superposition, double[] mod = null)
        {
            return Get_Weighted_SPL_Map(Rec_List, T_Bounds, SrcID, Coherent_Superposition, false, mod);
        }

        public static double[] Get_SPLC_Map(PachMapReceiver[] Rec_List, double[] T_Bounds, List<int> SrcID, bool Coherent_Superposition, double[] mod = null)
        {
            return Get_Weighted_SPL_Map(Rec_List, T_Bounds, SrcID, Coherent_Superposition, true, mod);
        }

        private static double[] Get_Weighted_SPL_Map(PachMapReceiver[] Rec_List, double[] T_Bounds, List<int> SrcID, bool Coherent_Superposition, bool C_Weighted, double[] mod)
        {
            mod = mod == null ? new double[SrcID.Max() + 1] : (double[])mod.Clone();

            for (int i = 0; i < mod.Length; i++)
            {
                mod[i] = Math.Pow(10, mod[i] / 10);
            }

            //T in ms.
            //Calculate SPL values...
            bool fullResponse = T_Bounds == null;
            bool coherent = Coherent_Superposition && (!fullResponse || Rec_List[0].SampleCT > 1);
            int sampleRate = coherent ? 44100 : Rec_List[0].SampleRate;
            int T_Max = fullResponse ? int.MaxValue : (int)Math.Floor(T_Bounds.Max() * sampleRate / 1000.0);
            int T_Min = fullResponse ? 0 : Math.Max(0, (int)Math.Floor(T_Bounds.Min() * sampleRate / 1000.0));
            double[] SPL_Values = new double[Rec_List[0].Rec_List.Length];

            double[] AFactors = C_Weighted ? AcousticalMath.C_Weighting_Factors(Rec_List[0].Third_Oct) : new double[8] { Math.Pow(10, (-26.2 / 10)), Math.Pow(10, (-16.1 / 10)), Math.Pow(10, (-8.6 / 10)), Math.Pow(10, (-3.2 / 10)), 1, Math.Pow(10, (1.2 / 10)), Math.Pow(10, (1.0 / 10)), Math.Pow(10, (-1.1 / 10)) };
            if (!C_Weighted && Rec_List[0].Third_Oct)
            {
                double[] centers = AcousticalMath.ThirdOctaveCenters();
                AFactors = centers.Select(frequency =>
                {
                    double f2 = frequency * frequency;
                    double response = 12194 * 12194 * f2 * f2 / ((f2 + 20.6 * 20.6) * Math.Sqrt((f2 + 107.7 * 107.7) * (f2 + 737.9 * 737.9)) * (f2 + 12194 * 12194));
                    return response * response * Math.Pow(10, .2);
                }).ToArray();
            }
            for (int i = 0; i < Rec_List[0].Rec_List.Length; i++)
            {
                if (coherent)
                {
                    double[] hist = Get_Map_Pressure(Rec_List, SrcID, i, mod, fullResponse ? null : 0, fullResponse);

                    double histtotal = 0;
                    for (int oct = 0; oct < (Rec_List[0].Third_Oct ? 24 : 8); oct++)
                    {
                        double[] histtemp = Rec_List[0].Third_Oct ? Audio.Pach_SP.FIR_Third_Bandpass(hist, oct, 44100, 0) : Audio.Pach_SP.FIR_Bandpass(hist, oct, 44100, 0);
                        for (int j = T_Min; j < Math.Min(T_Max, histtemp.Length); j++) histtotal += histtemp[j] * histtemp[j] * AFactors[oct] / Rec_List[0].Rec_List[i].Rho_C;
                    }

                    SPL_Values[i] = 10 * Math.Log10(histtotal / 1E-12);
                }
                else
                {
                    double E_Sum = 0;
                    foreach (int S_ID in SrcID)
                    {
                        var map = Rec_List[S_ID];
                        int arrival = fullResponse ? 0 : (int)(((Map_Receiver)map.Rec_List[i]).Direct_Time * sampleRate);
                        for (int oct = 0; oct < AFactors.Length; oct++)
                        {
                            double[] hist = fullResponse ? map.Rec_List[i].GetEnergyHistogram(oct) : map.GetEnergyHistogram(oct, map.delay_ms, i);
                            double E_oct_Sum = 0;
                            for (int t = Math.Max(0, T_Min - arrival); t < Math.Min(hist.Length, T_Max - arrival); t++)
                                E_oct_Sum += hist[t];
                            E_Sum += E_oct_Sum * AFactors[oct] * mod[S_ID];
                        }
                    }

                    SPL_Values[i] = AcousticalMath.SPL_Intensity(Math.Abs(E_Sum));
                }
            }

            return SPL_Values;
        }

        private static double[] Get_Map_Pressure(PachMapReceiver[] Rec_List, List<int> SrcID, int receiver, double[] mod, int? zero, bool includeTail)
        {
            const int sampleRate = 44100;
            int start = zero ?? (int)Math.Floor(SrcID.Min(source =>
                ((Map_Receiver)Rec_List[source].Rec_List[receiver]).Direct_Time + Rec_List[source].delay_ms / 1000.0) * sampleRate);
            var hist = new double[(int)Math.Ceiling(Rec_List[0].SampleCT * (double)sampleRate / Rec_List[0].SampleRate)];
            foreach (int S_ID in SrcID)
            {
                var map = Rec_List[S_ID];
                map.GetFilter(receiver, out double[] pressure);
                pressure = Audio.Pach_SP.Filter2Signal(pressure, map.SWL, sampleRate, 0);
                int arrival = (int)Math.Floor((((Map_Receiver)map.Rec_List[receiver]).Direct_Time + map.delay_ms / 1000.0) * sampleRate) - start;
                if (includeTail && arrival + pressure.Length > hist.Length)
                    Array.Resize(ref hist, arrival + pressure.Length);

                double gain = Math.Sqrt(mod[S_ID]);
                for (int t = Math.Max(0, -arrival); t < Math.Min(pressure.Length, hist.Length - arrival); t++)
                    hist[t + arrival] += pressure[t] * gain;
            }
            return hist;
        }

        /// <summary>
        /// Plot energy directions based on the time range specified.
        /// </summary>
        /// <param name="SPL_Bounds">The boundaries of SPL domain to be used.</param>
        /// <param name="T_Bounds">The boundaries of time domain to be used.</param>
        /// <param name="S_OFFSET">S value offset (HSV Color system.)</param>
        /// <param name="S_BREADTH">S value breadth (HSV Color system.)</param>
        /// <param name="V_OFFSET">V value offset (HSV Color system.)</param>
        /// <param name="V_BREADTH">V value breadth (HSV Color system.)</param>
        /// <param name="Octave">The octave band to plot...</param>
        /// <returns>On Mesh with color assignments matching the input parameters and output variables.</returns>
        public static Vector[] Get_Directional_Map(PachMapReceiver[] Rec_List, double[] T_Bounds, int Octave, List<int> SrcID)
        {
            return Get_Directional_Map(Rec_List, T_Bounds, Octave, SrcID, null);
        }

        public static Vector[] Get_Directional_Map(PachMapReceiver[] Rec_List, double[] T_Bounds, int Octave, List<int> SrcID, IReadOnlyList<int> receiverIndices)
        {
            //T in ms.
            //Calculate SPL values...
            int T_Max = (int)Math.Floor(T_Bounds.Max() * Rec_List[0].SampleRate / 1000.0);
            int T_Min = Math.Max(0, (int)Math.Floor(T_Bounds.Min() * Rec_List[0].SampleRate / 1000.0));
            Vector[] dir = new Vector[receiverIndices?.Count ?? Rec_List[0].Rec_List.Length];

            for (int r = 0; r < dir.Length; r++)
            {
                int i = receiverIndices == null ? r : receiverIndices[r];
                Vector V = new Vector();
                foreach (int S_ID in SrcID)
                {
                    int delay = (int)Math.Floor(Rec_List[S_ID].delay_ms * Rec_List[S_ID].SampleRate / 1000.0);
                    for (int t = Math.Max(0, T_Min - delay); t < Math.Min(Rec_List[S_ID].SampleCT, T_Max - delay); t++)
                    {
                        V += Rec_List[S_ID].Directions_Pos(Octave, t, i);
                        V += Rec_List[S_ID].Directions_Neg(Octave, t, i);
                    }
                }
                if (V.Length() > 0) V.Normalize();
                dir[r] = V;
            }

            return dir;
        }

        /// <summary>
        /// Assigns colors to parameter values on a Rhinoceros mesh.
        /// </summary>
        /// <param name="Values">The values of the data points</param>
        /// <param name="Bounds">Parameter bounds</param>
        /// <param name="H_OFFSET">H value offset (HSV Color system.)</param>
        /// <param name="H_BREADTH">H value breadth (HSV Color system.)</param>
        /// <param name="S_OFFSET">S value offset (HSV Color system.)</param>
        /// <param name="S_BREADTH">S value breadth (HSV Color system.)</param>
        /// <param name="V_OFFSET">V value offset (HSV Color system.)</param>
        /// <param name="V_BREADTH">V value breadth (HSV Color system.)</param>
        /// <returns>the array of color assignments which fit neatly into the mesh </returns>
        public static Eto.Drawing.Color[] SetColors(double[] Values, double[] Bounds, Pach_Graphics.Colorscale c)
        {
            Eto.Drawing.Color[] Mesh_Colors = new Eto.Drawing.Color[Values.Length];
            double Scale_Breadth = Bounds[1] - Bounds[0];

            for (int i = 0; i < Values.Length; i++)
            {
                Eto.Drawing.Color color = c.GetValue(Values[i], Bounds[0], Bounds[1]);
                Mesh_Colors[i] = color;
            }
            return Mesh_Colors;
        }

        /// <summary>Repairs the plotted values in place before assigning colors.</summary>
        public static Eto.Drawing.Color[] SetColors(PachMapReceiver map, double[] Values, double[] Bounds, Pach_Graphics.Colorscale c)
        {
            map.Repair_Map_Values(Values);
            return SetColors(Values, Bounds, c);
        }

        /// <summary>Interpolates isolated invalid map values and sets adjacent invalid values to zero.</summary>
        public void Repair_Map_Values(double[] Values)
        {
            int first = Array.FindIndex(Values, value => !double.IsFinite(value));
            if (first < 0) return;

            var repairs = new List<(int index, double value)>();
            var neighbors = new HashSet<int>();
            bool hasTopology = Map_Mesh != null && Values.Length == (Rec_Vertex ? Map_Mesh.Vertex_Count : Map_Mesh.Polygon_Count);
            for (int i = first; i < Values.Length; i++)
            {
                if (double.IsFinite(Values[i])) continue;

                neighbors.Clear();
                if (hasTopology)
                {
                    foreach (int neighbor in Receiver_Neighbors(Map_Mesh, Rec_Vertex, i))
                    {
                        if (!double.IsFinite(Values[neighbor]))
                        {
                            neighbors.Clear();
                            break;
                        }
                        neighbors.Add(neighbor);
                    }
                }

                double value = 0;
                foreach (int neighbor in neighbors) value += Values[neighbor] / neighbors.Count;
                repairs.Add((i, value));
            }

            // Evaluate every neighborhood against the original values.
            foreach (var repair in repairs) Values[repair.index] = repair.value;
        }

        public static double[] Get_EchoCritPercent_Map(PachMapReceiver[] Rec_List, int Octave, List<int> SrcID)
        {
            return Get_EchoCritPercent_Map(Rec_List, Octave, SrcID, null);
        }

        public static double[] Get_EchoCritPercent_Map(PachMapReceiver[] Rec_List, int Octave, List<int> SrcID, IReadOnlyList<int> receiverIndices)
        {
            if (Rec_List.Length != 1) return null;
            //T in ms.
            //Calculate C values...
            double[] E_Values = new double[receiverIndices?.Count ?? Rec_List[0].Rec_List.Length];

            bool Echo10, Echo50;
            double[] EKG, PercEcho;

            for (int r = 0; r < E_Values.Length; r++)
            {
                int i = receiverIndices == null ? r : receiverIndices[r];
                double[] hist = null;
                //double E_Sum = 0;

                int zero = 0;

                double z = double.MaxValue;
                foreach (int S_ID in SrcID)
                {
                    double t = (Rec_List[S_ID].Rec_List[i] as Map_Receiver).Direct_Time;
                    if (z > t) z = t;
                }
                zero = (int)(z * 44100);

                hist = new double[(int)Math.Ceiling(Rec_List[0].SampleCT * 44100.0 / Rec_List[0].SampleRate) + 4096];

                foreach (int S_ID in SrcID)
                {
                    double[] P;
                    if (receiverIndices != null && !Rec_List[S_ID].HasFilter(i)) Rec_List[S_ID].Rec_List[i].Create_Filter();
                    Rec_List[S_ID].GetFilter(i, out P);
                    P = Audio.Pach_SP.Filter2Signal(P, Rec_List[S_ID].SWL, 44100, 0);

                    int arrival = (int)((Rec_List[S_ID].Rec_List[i] as Map_Receiver).Direct_Time * 44100) - zero;

                    for (int j = 0; j < P.Length; j++)
                    {
                        int t = j + arrival;
                        if (t >= hist.Length) break;

                        hist[t] += P[j];
                    }
                }

                if (Octave < (Rec_List[0].Third_Oct ? 24 : 8)) hist = (Rec_List[0].Third_Oct ? Audio.Pach_SP.FIR_Third_Bandpass(hist, Octave, 44100, 0) : Audio.Pach_SP.FIR_Bandpass(hist, Octave, 44100, 0));

                AcousticalMath.EchoCriterion(hist, 44100, (Rec_List[0].Rec_List[i] as Map_Receiver).Direct_Time, true, out EKG, out PercEcho, out Echo10, out Echo50);
                E_Values[r] = PercEcho.Max();
            }

            return E_Values;
        }

        /// <summary>
        /// Creates a map of the C-80 values of the room
        /// </summary>
        /// <param name="C_Bounds"></param>
        /// <param name="C_Cutoff"></param>
        /// <param name="H_OFFSET">H value offset (HSV Color system.)</param>
        /// <param name="H_BREADTH">H value breadth (HSV Color system.)</param>
        /// <param name="S_OFFSET">S value offset (HSV Color system.)</param>
        /// <param name="S_BREADTH">S value breadth (HSV Color system.)</param>
        /// <param name="V_OFFSET">V value offset (HSV Color system.)</param>
        /// <param name="V_BREADTH">V value breadth (HSV Color system.)</param>
        /// <param name="Octave">The octave band to plot...</param>
        /// <returns>On Mesh with color assignments matching the input parameters and output variables.</returns>
        public static double[] Get_Clarity_Map(PachMapReceiver[] Rec_List, int C_Cutoff, int Octave, List<int> SrcID, bool Coherent_Superposition)
        {
            return Get_Clarity_Map(Rec_List, C_Cutoff, Octave, SrcID, Coherent_Superposition, null);
        }

        public static double[] Get_Clarity_Map(PachMapReceiver[] Rec_List, int C_Cutoff, int Octave, List<int> SrcID, bool Coherent_Superposition, IReadOnlyList<int> receiverIndices)
        {
            //T in ms.
            //Calculate C values...
            double[] C_Values = new double[receiverIndices?.Count ?? Rec_List[0].Rec_List.Length];

            if (Coherent_Superposition)
            {
                for (int r = 0; r < C_Values.Length; r++)
                {
                    int i = receiverIndices == null ? r : receiverIndices[r];
                    double origin = SrcID.Min(source => ((Map_Receiver)Rec_List[source].Rec_List[i]).Direct_Time + Rec_List[source].delay_ms / 1000.0);
                    int length = SrcID.Max(source => (int)Math.Ceiling(Rec_List[source].SampleCT * 44100.0 / Rec_List[source].SampleRate +
                        (((Map_Receiver)Rec_List[source].Rec_List[i]).Direct_Time + Rec_List[source].delay_ms / 1000.0 - origin) * 44100)) + 16384;
                    double[] hist = new double[length];
                    foreach (int S_ID in SrcID)
                    {
                        double[] P;
                        if (!Rec_List[S_ID].HasFilter(i)) Rec_List[S_ID].Rec_List[i].Create_Filter();
                        Rec_List[S_ID].GetFilter(i, out P);
                        P = Audio.Pach_SP.Filter2Signal(P, Rec_List[S_ID].SWL, 44100, 0);

                        int arrival = (int)Math.Floor((((Map_Receiver)Rec_List[S_ID].Rec_List[i]).Direct_Time + Rec_List[S_ID].delay_ms / 1000.0 - origin) * 44100);

                        for (int j = Math.Max(0, -arrival); j < P.Length; j++)
                        {
                            int t = j + arrival;
                            if (t >= hist.Length) break;

                            hist[t] += P[j];
                        }
                    }

                    if (Octave < (Rec_List[0].Third_Oct ? 24 : 8)) hist = (Rec_List[0].Third_Oct ? Audio.Pach_SP.FIR_Third_Bandpass(hist, Octave, 44100, 0) : Audio.Pach_SP.FIR_Bandpass(hist, Octave, 44100, 0));

                    for (int t = 0; t < hist.Length; t++) hist[t] *= hist[t];

                    C_Values[r] = AcousticalMath.Clarity(hist, 44100, (double)C_Cutoff/1000d, 0, true);
                }
            }
            else
            {
                for (int r = 0; r < C_Values.Length; r++)
                {
                    int i = receiverIndices == null ? r : receiverIndices[r];
                    C_Values[r] = AcousticalMath.Clarity(IR_Construction.ETCurve(null, null, Rec_List, Rec_List[0].CutOffTime, Rec_List[0].SampleRate, Octave, i, SrcID, true), Rec_List[0].SampleRate, (double)C_Cutoff / 1000d, SrcID.Min(source => Rec_List[source].delay_ms / 1000.0), false);
                }
            }

            return C_Values;
        }

        /// <summary>Calculate LF or LE in percent, using the Hybrid lateral-energy conventions.</summary>
        public static double[] Get_Lateral_Map(PachMapReceiver[] Rec_List, int Octave, List<int> SrcID, bool Coherent_Superposition, bool Fraction, double Altitude, double Azimuth, bool FaceSourceCenter)
        {
            return Get_Lateral_Map(Rec_List, Octave, SrcID, Coherent_Superposition, Fraction, Altitude, Azimuth, FaceSourceCenter, null);
        }

        public static double[] Get_Lateral_Map(PachMapReceiver[] Rec_List, int Octave, List<int> SrcID, bool Coherent_Superposition, bool Fraction, double Altitude, double Azimuth, bool FaceSourceCenter, IReadOnlyList<int> receiverIndices)
        {
            if (SrcID.Count == 0 || SrcID.Any(source => !Rec_List[source].Directional || Rec_List[source].Time1Pt || Rec_List[source].SampleCT <= 1))
                throw new ArgumentException("Lateral parameters require time-resolved maps calculated with directionality tracking.");

            Point center = new Point(Rec_List.Average(source => source.Src.x), Rec_List.Average(source => source.Src.y), Rec_List.Average(source => source.Src.z));
            double[] values = new double[receiverIndices?.Count ?? Rec_List[0].Rec_List.Length];
            int rate = Coherent_Superposition ? 44100 : Rec_List[0].SampleRate;
            int bands = Rec_List[0].Third_Oct ? 24 : 8;
            for (int r = 0; r < values.Length; r++)
            {
                int receiver = receiverIndices == null ? r : receiverIndices[r];
                double altitude = Altitude, azimuth = Azimuth;
                if (FaceSourceCenter)
                {
                    Vector facing = center - Rec_List[0].Rec_List[receiver].Origin;
                    if (facing.Length() > 0)
                        PachTools.World_Angles(center, Rec_List[0].Rec_List[receiver].Origin, true, out altitude, out azimuth);
                }
                double origin = SrcID.Min(source => ((Map_Receiver)Rec_List[source].Rec_List[receiver]).Direct_Time + Rec_List[source].delay_ms / 1000);
                int length = SrcID.Max(source => (int)Math.Ceiling(Rec_List[source].SampleCT * (double)rate / Rec_List[source].SampleRate +
                    (((Map_Receiver)Rec_List[source].Rec_List[receiver]).Direct_Time + Rec_List[source].delay_ms / 1000 - origin) * rate));
                if (Coherent_Superposition) length += 16384;
                double[] total = new double[length], lateral = new double[length];
                foreach (int source in SrcID)
                {
                    PachMapReceiver map = Rec_List[source];
                    int start = (int)Math.Floor((((Map_Receiver)map.Rec_List[receiver]).Direct_Time + map.delay_ms / 1000 - origin) * rate);
                    double[] energy, direction;
                    if (Coherent_Superposition)
                    {
                        if (map.Filter_3Axis(receiver) == null) map.Rec_List[receiver].Create_Filter();
                        map.GetFilter(receiver, out energy);
                        energy = Audio.Pach_SP.Filter2Signal(energy, map.SWL, rate, 0);
                        direction = IR_Construction.AurFilter_Fig8_3Axis(null, null, map, map.CutOffTime, rate, receiver, true, altitude, azimuth, true, true)[1];
                        direction = Audio.Pach_SP.Filter2Signal(direction, map.SWL, rate, 0);
                    }
                    else
                    {
                        energy = map.Rec_List[receiver].GetEnergyHistogram(Octave);
                        direction = Fraction ? IR_Construction.ETCurve_1d_Tight(null, null, map, map.CutOffTime, rate, Octave, receiver, true, altitude, azimuth, true)[1] :
                            IR_Construction.ETCurve_1d(null, null, map, map.CutOffTime, rate, Octave, receiver, true, -altitude, azimuth, true)[1];
                    }
                    for (int sample = Math.Max(0, -start); sample < energy.Length && start + sample < length; sample++) total[start + sample] += energy[sample];
                    for (int sample = Math.Max(0, -start); sample < direction.Length && start + sample < length; sample++) lateral[start + sample] += direction[sample];
                }
                if (Coherent_Superposition)
                {
                    if (Octave < bands)
                    {
                        total = Rec_List[0].Third_Oct ? Audio.Pach_SP.FIR_Third_Bandpass(total, Octave, rate, 0) : Audio.Pach_SP.FIR_Bandpass(total, Octave, rate, 0);
                        lateral = Rec_List[0].Third_Oct ? Audio.Pach_SP.FIR_Third_Bandpass(lateral, Octave, rate, 0) : Audio.Pach_SP.FIR_Bandpass(lateral, Octave, rate, 0);
                    }
                    double rhoC = Rec_List[SrcID[0]].Rec_List[receiver].Rho_C;
                    for (int sample = 0; sample < total.Length; sample++)
                    {
                        total[sample] *= total[sample] / rhoC;
                        lateral[sample] *= lateral[sample] / rhoC;
                    }
                }
                values[r] = 100 * (Fraction ? AcousticalMath.Lateral_Fraction(total, lateral, rate, 0, Coherent_Superposition) :
                    AcousticalMath.Lateral_Efficiency(total, lateral, rate, 0, Coherent_Superposition));
            }
            return values;
        }

        /// <summary>
        /// Creates a map of the Definition value of the room.
        /// </summary>
        /// <param name="D_Bounds"></param>
        /// <param name="H_OFFSET">H value offset (HSV Color system.)</param>
        /// <param name="H_BREADTH">H value breadth (HSV Color system.)</param>
        /// <param name="S_OFFSET">S value offset (HSV Color system.)</param>
        /// <param name="S_BREADTH">S value breadth (HSV Color system.)</param>
        /// <param name="V_OFFSET">V value offset (HSV Color system.)</param>
        /// <param name="V_BREADTH">V value breadth (HSV Color system.)</param>
        /// <param name="Octave">The octave band to plot...</param>
        /// <returns>On Mesh with color assignments matching the input parameters and output variables.</returns>
        public static double[] Get_Definition_Map(PachMapReceiver[] Rec_List, int Octave, List<int> SrcID, bool Coherent_Superposition)
        {
            return Get_Definition_Map(Rec_List, Octave, SrcID, Coherent_Superposition, null);
        }

        public static double[] Get_Definition_Map(PachMapReceiver[] Rec_List, int Octave, List<int> SrcID, bool Coherent_Superposition, IReadOnlyList<int> receiverIndices)
        {
            //T in ms.
            //Calculate C values...
            double[] D_Values = new double[receiverIndices?.Count ?? Rec_List[0].Rec_List.Length];

            if (Coherent_Superposition)
            {
                for (int r = 0; r < D_Values.Length; r++)
                {
                    int i = receiverIndices == null ? r : receiverIndices[r];
                    double origin = SrcID.Min(source => ((Map_Receiver)Rec_List[source].Rec_List[i]).Direct_Time + Rec_List[source].delay_ms / 1000.0);
                    int length = SrcID.Max(source => (int)Math.Ceiling(Rec_List[source].SampleCT * 44100.0 / Rec_List[source].SampleRate +
                        (((Map_Receiver)Rec_List[source].Rec_List[i]).Direct_Time + Rec_List[source].delay_ms / 1000.0 - origin) * 44100)) + 16384;
                    double[] hist = new double[length];
                    foreach (int S_ID in SrcID)
                    {
                        double[] P;
                        if (!Rec_List[S_ID].HasFilter(i)) Rec_List[S_ID].Rec_List[i].Create_Filter();
                        Rec_List[S_ID].GetFilter(i, out P);
                        P = Audio.Pach_SP.Filter2Signal(P, Rec_List[S_ID].SWL, 44100, 0);

                        int arrival = (int)Math.Floor((((Map_Receiver)Rec_List[S_ID].Rec_List[i]).Direct_Time + Rec_List[S_ID].delay_ms / 1000.0 - origin) * 44100);

                        for (int j = Math.Max(0, -arrival); j < P.Length; j++)
                        {
                            int t = j + arrival;
                            if (t >= hist.Length) break;

                            hist[t] += P[j];
                        }
                    }

                    if (Octave < (Rec_List[0].Third_Oct ? 24 : 8)) hist = (Rec_List[0].Third_Oct ? Audio.Pach_SP.FIR_Third_Bandpass(hist, Octave, 44100, 0) : Audio.Pach_SP.FIR_Bandpass(hist, Octave, 44100, 0));

                    for (int t = 0; t < hist.Length; t++) hist[t] *= hist[t];

                    D_Values[r] = AcousticalMath.Definition(hist, 44100, 0.05, 0, true);
                }
            }
            else
            {
                for (int r = 0; r < D_Values.Length; r++)
                {
                    int i = receiverIndices == null ? r : receiverIndices[r];
                    D_Values[r] = AcousticalMath.Definition(IR_Construction.ETCurve(null, null, Rec_List, Rec_List[0].CutOffTime, Rec_List[0].SampleRate, Octave, i, SrcID, true), Rec_List[0].SampleRate, 0.05, SrcID.Min(source => Rec_List[source].delay_ms / 1000.0), false);
                }
            }

            return D_Values;
        }

        /// <summary>
        /// Creates a map of the Reverberation Time in the room.
        /// </summary>
        /// <param name="STI_Bounds"></param>
        /// <param name="H_OFFSET">H value offset (HSV Color system.)</param>
        /// <param name="H_BREADTH">H value breadth (HSV Color system.)</param>
        /// <param name="S_OFFSET">S value offset (HSV Color system.)</param>
        /// <param name="S_BREADTH">S value breadth (HSV Color system.)</param>
        /// <param name="V_OFFSET">V value offset (HSV Color system.)</param>
        /// <param name="V_BREADTH">V value breadth (HSV Color system.)</param>
        /// <param name="Octave">The octave band to plot...</param>
        /// <returns>On Mesh with color assignments matching the input parameters and output variables.</returns>
        public static double[] Get_RT_Map(PachMapReceiver[] Rec_List, int Decay_Depth, int Octave, List<int> SrcID, bool Coherent_Superposition)
        {
            return Get_RT_Map(Rec_List, Decay_Depth, Octave, SrcID, Coherent_Superposition, null);
        }

        public static double[] Get_RT_Map(PachMapReceiver[] Rec_List, int Decay_Depth, int Octave, List<int> SrcID, bool Coherent_Superposition, IReadOnlyList<int> receiverIndices)
        {
            //T in ms.
            //Calculate T-X values...

            double[] RT_Values = new double[receiverIndices?.Count ?? Rec_List[0].Rec_List.Length];

            if (Coherent_Superposition)
            {
                for (int r = 0; r < RT_Values.Length; r++)
                {
                    int i = receiverIndices == null ? r : receiverIndices[r];
                    double[] hist = new double[(int)Math.Ceiling(Rec_List[0].SampleCT * 44100.0 / Rec_List[0].SampleRate)];

                    int zero = 0;
                    double z = double.MaxValue;
                    foreach (int S_ID in SrcID)
                    {
                        double t = (Rec_List[S_ID].Rec_List[i] as Map_Receiver).Direct_Time;
                        if (z > t) z = t;
                    }
                    zero = (int)Math.Floor(z * 44100);

                    foreach (int S_ID in SrcID)
                    {
                        double[] P;
                        Rec_List[S_ID].GetFilter(i, out P);
                        P = Audio.Pach_SP.Filter2Signal(P, Rec_List[S_ID].SWL, 44100, 0);

                        int arrival = (int)Math.Floor((Rec_List[S_ID].Rec_List[i] as Map_Receiver).Direct_Time * 44100) - zero;

                        for (int j = 0; j < P.Length; j++)
                        {
                            int t = j + arrival;
                            if (t >= hist.Length) break;

                            hist[t] += P[j];
                        }
                    }

                    if (Octave < (Rec_List[0].Third_Oct ? 24 : 8)) hist = (Rec_List[0].Third_Oct ? Audio.Pach_SP.FIR_Third_Bandpass(hist, Octave, 44100, 0) : Audio.Pach_SP.FIR_Bandpass(hist, Octave, 44100, 0));

                    for (int t = 0; t < hist.Length; t++) hist[t] *= hist[t];

                    double[] SI = AcousticalMath.Schroeder_Integral(hist);
                    RT_Values[r] = AcousticalMath.T_X(SI, Decay_Depth, 44100);
                }
            }
            else
            {
                for (int r = 0; r < RT_Values.Length; r++)
                {
                    int i = receiverIndices == null ? r : receiverIndices[r];
                    double[] SI = AcousticalMath.Schroeder_Integral(IR_Construction.ETCurve(null, null, Rec_List, Rec_List[0].CutOffTime, Rec_List[0].SampleRate, Octave, i, SrcID, true));
                    RT_Values[r] = AcousticalMath.T_X(SI, Decay_Depth, Rec_List[0].SampleRate);
                }
            }

            return RT_Values;
        }

        /// <summary>
        /// Creates a map of the Speech Transmission Index in the room.
        /// </summary>
        /// <param name="Rec_List"></param>
        /// <param name="STI_Bounds"></param>
        /// <param name="c"></param>
        /// <param name="NoiseSPL"></param>
        /// <param name="SrcID"></param>
        /// <param name="type"> 0 for 2003 general, 1 for Male, 2 for Female</param>
        /// <returns>On Mesh with color assignments matching the input parameters and output variables.</returns>
        public static double[] Get_STI_Map(PachMapReceiver[] Rec_List, double[] NoiseSPL, List<int> SrcID, int type, bool Coherent_Superposition)
        {
            double[] STI_Values = new double[Rec_List[0].Rec_List.Length];
            if (type < 0 || type > 2) return STI_Values;
            if (Coherent_Superposition)
            {
                System.Threading.Tasks.Parallel.For(0, Rec_List[0].Rec_List.Length, i =>
                {
                    double[] hist = new double[(int)Math.Ceiling(Rec_List[0].SampleCT * 44100.0 / Rec_List[0].SampleRate)];

                    int zero = 0;
                    double z = double.MaxValue;
                    foreach (int S_ID in SrcID)
                    {
                        double t = (Rec_List[S_ID].Rec_List[i] as Map_Receiver).Direct_Time;
                        if (z > t) z = t;
                    }
                    zero = (int)Math.Floor(z * 44100);

                    foreach (int S_ID in SrcID)
                    {
                        double[] P;
                        Rec_List[S_ID].GetFilter(i, out P);
                        P = Audio.Pach_SP.Filter2Signal(P, Rec_List[S_ID].SWL, 44100, 0);

                        int arrival = (int)Math.Floor((Rec_List[S_ID].Rec_List[i] as Map_Receiver).Direct_Time * 44100) - zero;

                        for (int j = 0; j < P.Length; j++)
                        {
                            int t = j + arrival;
                            if (t >= hist.Length) break;

                            hist[t] += P[j];
                        }
                    }

                    double[][] ETC = new double[8][];
                    for (int oct = 0; oct < 8; oct++)
                    {
                        double[] h = Audio.Pach_SP.FIR_Bandpass(hist, oct, 44100, 0);
                        ETC[oct] = new double[hist.Length];
                        for (int t = 0; t < hist.Length; t++) ETC[oct][t] = h[t] * h[t] / Rec_List[0].Rec_List[i].Rho_C;
                    }
                    STI_Values[i] = AcousticalMath.Speech_Transmission_Index(ETC, 1.2 * 343, NoiseSPL, 44100)[type];
                });
            }
            else
            {
                System.Threading.Tasks.Parallel.For(0, Rec_List[0].Rec_List.Length, i =>
                {
                    double[][] ETC = new double[8][];
                    for (int oct = 0; oct < 8; oct++) ETC[oct] = IR_Construction.ETCurveOctave(null, null, Rec_List, Rec_List[0].CutOffTime, Rec_List[0].SampleRate, oct, i, SrcID, true);
                    STI_Values[i] = AcousticalMath.Speech_Transmission_Index(ETC, 1.2 * 343, NoiseSPL, Rec_List[0].SampleRate)[type];
                });
            }

            return STI_Values;
        }

        /// <summary>
        /// Creates an Early Decay Time Map
        /// </summary>
        /// <param name="EDT_Bounds"></param>
        /// <param name="H_OFFSET">H value offset (HSV Color system.)</param>
        /// <param name="H_BREADTH">H value breadth (HSV Color system.)</param>
        /// <param name="S_OFFSET">S value offset (HSV Color system.)</param>
        /// <param name="S_BREADTH">S value breadth (HSV Color system.)</param>
        /// <param name="V_OFFSET">V value offset (HSV Color system.)</param>
        /// <param name="V_BREADTH">V value breadth (HSV Color system.)</param>
        /// <param name="Octave">The octave band to plot...</param>
        /// <returns>On Mesh with color assignments matching the input parameters and output variables.</returns>
        public static double[] Get_EDT_Map(PachMapReceiver[] Rec_List, int Octave, List<int> SrcID, bool Coherent_Superposition)
        {
            return Get_EDT_Map(Rec_List, Octave, SrcID, Coherent_Superposition, null);
        }

        public static double[] Get_EDT_Map(PachMapReceiver[] Rec_List, int Octave, List<int> SrcID, bool Coherent_Superposition, IReadOnlyList<int> receiverIndices)
        {
            //T in ms.
            //Calculate C values...
            double[] EDT_Values = new double[receiverIndices?.Count ?? Rec_List[0].Rec_List.Length];

            if (Coherent_Superposition)
            {
                for (int r = 0; r < EDT_Values.Length; r++)
                {
                    int i = receiverIndices == null ? r : receiverIndices[r];
                    double[] hist = new double[(int)Math.Ceiling(Rec_List[0].SampleCT * 44100.0 / Rec_List[0].SampleRate)];

                    int zero = 0;
                    double z = double.MaxValue;
                    foreach (int S_ID in SrcID)
                    {
                        double t = (Rec_List[S_ID].Rec_List[i] as Map_Receiver).Direct_Time;
                        if (z > t) z = t;
                    }
                    zero = (int)Math.Floor(z * 44100);

                    foreach (int S_ID in SrcID)
                    {
                        double[] P;
                        Rec_List[S_ID].GetFilter(i, out P);
                        P = Audio.Pach_SP.Filter2Signal(P, Rec_List[S_ID].SWL, 44100, 0);

                        int arrival = (int)Math.Floor((Rec_List[S_ID].Rec_List[i] as Map_Receiver).Direct_Time * 44100) - zero;

                        for (int j = 0; j < P.Length; j++)
                        {
                            int t = j + arrival;
                            if (t >= hist.Length) break;

                            hist[t] += P[j];
                        }
                    }

                    if (Octave < (Rec_List[0].Third_Oct ? 24 : 8)) hist = (Rec_List[0].Third_Oct ? Audio.Pach_SP.FIR_Third_Bandpass(hist, Octave, 44100, 0) : Audio.Pach_SP.FIR_Bandpass(hist, Octave, 44100, 0));

                    for (int t = 0; t < hist.Length; t++) hist[t] *= hist[t];

                    double[] SI = AcousticalMath.Schroeder_Integral(hist);
                    EDT_Values[r] = AcousticalMath.EarlyDecayTime(SI, 44100);
                }
            }
            else
            {
                for (int r = 0; r < EDT_Values.Length; r++)
                {
                    int i = receiverIndices == null ? r : receiverIndices[r];
                    double[] SI = AcousticalMath.Schroeder_Integral(IR_Construction.ETCurve(null, null, Rec_List, Rec_List[0].CutOffTime, Rec_List[0].SampleRate, Octave, i, SrcID, true));
                    EDT_Values[r] = AcousticalMath.EarlyDecayTime(SI, Rec_List[0].SampleRate);
                }
            }

            return EDT_Values;
        }

        /// <summary>
        /// Creates a strength map
        /// </summary>
        /// <param name="G_Bounds"></param>
        /// <param name="Ref_Hist"></param>
        /// <param name="H_OFFSET">H value offset (HSV Color system.)</param>
        /// <param name="H_BREADTH">H value breadth (HSV Color system.)</param>
        /// <param name="S_OFFSET">S value offset (HSV Color system.)</param>
        /// <param name="S_BREADTH">S value breadth (HSV Color system.)</param>
        /// <param name="V_OFFSET">V value offset (HSV Color system.)</param>
        /// <param name="V_BREADTH">V value breadth (HSV Color system.)</param>
        /// <param name="Octave">The octave band to plot...</param>
        /// <returns>On Mesh with color assignments matching the input parameters and output variables.</returns>
        public static double[] Get_G_Map(PachMapReceiver[] Rec_List, int Octave, double SWL, int SrcID, bool Coherent_Superposition)
        {
            return Get_G_Map(Rec_List, Octave, SWL, SrcID, Coherent_Superposition, null);
        }

        public static double[] Get_G_Map(PachMapReceiver[] Rec_List, int Octave, double SWL, int SrcID, bool Coherent_Superposition, IReadOnlyList<int> receiverIndices)
        {
            //T in ms.
            //Calculate C values...
            double[] G_Values = new double[receiverIndices?.Count ?? Rec_List[0].Rec_List.Length];

            if (Coherent_Superposition)
            {
                for (int r = 0; r < G_Values.Length; r++)
                {
                    int i = receiverIndices == null ? r : receiverIndices[r];
                    double[] hist = new double[(int)Math.Ceiling(Rec_List[0].SampleCT * 44100.0 / Rec_List[0].SampleRate)];

                    int zero = 0;
                    double z = double.MaxValue;
                    //foreach (int S_ID in SrcID)
                    //{
                    double t = (Rec_List[SrcID].Rec_List[i] as Map_Receiver).Direct_Time;
                    if (z > t) z = t;
                    //}
                    zero = (int)Math.Floor(z * 44100);
                    //}

                    //foreach (int S_ID in SrcID)
                    //{
                    double[] P;
                    Rec_List[SrcID].GetFilter(i, out P);
                    P = Audio.Pach_SP.Filter2Signal(P, Rec_List[SrcID].SWL, 44100, 0);

                    int arrival = (int)Math.Floor((Rec_List[SrcID].Rec_List[i] as Map_Receiver).Direct_Time * 44100) - zero;

                    for (int j = 0; j < P.Length; j++)
                    {
                        int ti = j + arrival;
                        if (ti >= hist.Length) break;

                        hist[ti] += P[j];
                    }
                    //}

                    if (Octave < (Rec_List[0].Third_Oct ? 24 : 8)) hist = (Rec_List[0].Third_Oct ? Audio.Pach_SP.FIR_Third_Bandpass(hist, Octave, 44100, 0) : Audio.Pach_SP.FIR_Bandpass(hist, Octave, 44100, 0));

                    for (int j = 0; j < hist.Length; j++) hist[j] *= hist[j];

                    G_Values[r] = AcousticalMath.Strength(hist, SWL, Coherent_Superposition);
                }
            }
            else
            {
                for (int r = 0; r < G_Values.Length; r++)
                {
                    int i = receiverIndices == null ? r : receiverIndices[r];
                    G_Values[r] = AcousticalMath.Strength(Rec_List[SrcID].Rec_List[i].GetEnergyHistogram(Octave), SWL, Coherent_Superposition);
                }
            }

            return G_Values;
        }

        /// <summary>
        /// The number of receivers in the map receiver.
        /// </summary>
        public override int Count
        {
            get
            {
                return Rec_List.Length;
            }
        }

        uint no_of_boxes = 500;
        uint rayno;
        object ctlock = new object();
        protected uint assign_id()
        {
            lock (ctlock)
            {
                rayno++;
                if (rayno == no_of_boxes) { rayno = 0; } //reset_half(true);  }
                //else if (rayno == no_of_boxes_2) { reset_half(false); }
                return rayno;
            }
        }

        /// <summary>
        /// Checks receivers for intersections with a broadband ray (specular only). Records detections. Use after shooting a ray, but before adding the distance of ray travel to the total of distance traveled.
        /// </summary>
        /// <param name="R">a broadband ray.</param>
        /// <param name="Sumlength">the length of the ray before detection. Adds on the distance from the last reflection to the receiver.</param>
        /// <param name="EndPt">The point of the d</param>
        public override void CheckBroadbandRay(BroadRay R, Hare.Geometry.Point EndPt)
        {
            uint boxid = assign_id();
            int X, Y, Z, Xend, Yend, Zend;
            //Identify whether the Origin is inside the voxel grid...
            //double Sumlength = R.t_sum;

            Point temp_Origin = new Point(R.x, R.y, R.z);

            if (!OBox.IsPointInBox(R.x, R.y, R.z))
            {
                double t0 = 0;
                if (!OBox.Intersect(R, ref t0, ref temp_Origin)) return;
            }

            //Identify where the ray enters the voxel grid...
            X = (int)Math.Floor((temp_Origin.x - OBox.Min_PT.x) / VoxelDims.x);
            Y = (int)Math.Floor((temp_Origin.y - OBox.Min_PT.y) / VoxelDims.y);
            Z = (int)Math.Floor((temp_Origin.z - OBox.Min_PT.z) / VoxelDims.z);

            Xend = (int)Math.Floor((EndPt.x - OBox.Min_PT.x) / VoxelDims.x);
            Yend = (int)Math.Floor((EndPt.y - OBox.Min_PT.y) / VoxelDims.y);
            Zend = (int)Math.Floor((EndPt.z - OBox.Min_PT.z) / VoxelDims.z);

            double tDeltaX, tDeltaY, tDeltaZ;
            double tMaxX = 0, tMaxY = 0, tMaxZ = 0;

            int stepX, stepY, stepZ, OutX, OutY, OutZ;

            if (X < 0) X = 0;
            if (X >= VoxelCtX) X = VoxelCtX - 1;
            if (Y < 0) Y = 0;
            if (Y >= VoxelCtY) Y = VoxelCtY - 1;
            if (Z < 0) Z = 0;
            if (Z >= VoxelCtZ) Z = VoxelCtZ - 1;

            ///
            if ((R.dx < 0 && X < Xend) || (R.dx >= 0 && X > Xend)) return;
            if ((R.dy < 0 && Y < Yend) || (R.dy >= 0 && Y > Yend)) return;
            if ((R.dz < 0 && Z < Zend) || (R.dz >= 0 && Z > Zend)) return;
            ///

            if (R.dx < 0)
            {
                OutX = -1;
                stepX = -1;
                tMaxX = (Voxels[X, Y, Z].Min_PT.x - temp_Origin.x) / R.dx;
                tDeltaX = VoxelDims.x / R.dx * stepX;
            }
            else
            {
                OutX = VoxelCtX;
                stepX = 1;
                tMaxX = (Voxels[X, Y, Z].Max_PT.x - temp_Origin.x) / R.dx;
                tDeltaX = VoxelDims.x / R.dx * stepX;
            }

            if (R.dy < 0)
            {
                OutY = -1;
                stepY = -1;
                tMaxY = (Voxels[X, Y, Z].Min_PT.y - temp_Origin.y) / R.dy;
                tDeltaY = VoxelDims.y / R.dy * stepY;
            }
            else
            {
                OutY = VoxelCtY;
                stepY = 1;
                tMaxY = (Voxels[X, Y, Z].Max_PT.y - temp_Origin.y) / R.dy;
                tDeltaY = VoxelDims.y / R.dy * stepY;
            }

            if (R.dz < 0)
            {
                OutZ = -1;
                stepZ = -1;
                tMaxZ = (Voxels[X, Y, Z].Min_PT.z - temp_Origin.z) / R.dz;
                tDeltaZ = VoxelDims.z / R.dz * stepZ;
            }
            else
            {
                OutZ = VoxelCtZ;
                stepZ = 1;
                tMaxZ = (Voxels[X, Y, Z].Max_PT.z - temp_Origin.z) / R.dz;
                tDeltaZ = VoxelDims.z / R.dz * stepZ;
            }

            do
            {
                CheckReceivers_Broadband(R, EndPt, boxid, X, Y, Z);

                if (tMaxX < tMaxY)
                {
                    if (tMaxX < tMaxZ)
                    {
                        X += stepX;
                        if (X < 0 || X >= VoxelCtX)
                            return; /* outside grid */
                        tMaxX = tMaxX + tDeltaX;
                    }
                    else
                    {
                        Z += stepZ;
                        if (Z < 0 || Z >= VoxelCtZ)
                            return; /* outside grid */
                        tMaxZ = tMaxZ + tDeltaZ;
                    }
                }

                else
                {
                    if (tMaxY < tMaxZ)
                    {
                        Y += stepY;
                        if (Y < 0 || Y >= VoxelCtY)
                            return; /* outside grid */
                        tMaxY = tMaxY + tDeltaY;
                    }
                    else
                    {
                        Z += stepZ;
                        if (Z < 0 || Z >= VoxelCtZ)
                            return; /* outside grid */
                        tMaxZ = tMaxZ + tDeltaZ;
                    }
                }
            } while (X != Xend || Y != Yend || Z != Zend);
        }

        /// <summary>
        /// Checks receivers for intersections with a single octave ray (specular only). Records detections. Use after shooting a ray, but before adding the distance of ray travel to the total of distance traveled.
        /// </summary>
        /// <param name="R">a broadband ray.</param>
        /// <param name="Sumlength">the length of the ray before detection. Adds on the distance from the last reflection to the receiver.</param>
        /// <param name="EndPt">The point of the d</param>
        public override void CheckRay(OctaveRay R, Hare.Geometry.Point EndPt)
        {
            uint boxid = assign_id();
            int X, Y, Z, Xend, Yend, Zend;
            //Identify whether the Origin is inside the voxel grid...
            //double Sumlength = R.t_sum;

            Point temp_Origin = new Point(R.x, R.y, R.z);

            if (!OBox.IsPointInBox(R.x, R.y, R.z))
            {
                double t0 = 0;
                if (!OBox.Intersect(R, ref t0, ref temp_Origin)) return;
            }

            //Identify which voxel the Origin point is located in...

            //Identify where the ray enters the voxel grid...
            X = (int)Math.Floor((temp_Origin.x - OBox.Min_PT.x) / VoxelDims.x);
            Y = (int)Math.Floor((temp_Origin.y - OBox.Min_PT.y) / VoxelDims.y);
            Z = (int)Math.Floor((temp_Origin.z - OBox.Min_PT.z) / VoxelDims.z);

            Xend = (int)Math.Floor((EndPt.x - OBox.Min_PT.x) / VoxelDims.x);
            Yend = (int)Math.Floor((EndPt.y - OBox.Min_PT.y) / VoxelDims.y);
            Zend = (int)Math.Floor((EndPt.z - OBox.Min_PT.z) / VoxelDims.z);

            double tDeltaX, tDeltaY, tDeltaZ;
            double tMaxX = 0, tMaxY = 0, tMaxZ = 0;

            int stepX, stepY, stepZ, OutX, OutY, OutZ;

            if (X < 0) X = 0;
            if (X >= VoxelCtX) X = VoxelCtX - 1;
            if (Y < 0) Y = 0;
            if (Y >= VoxelCtY) Y = VoxelCtY - 1;
            if (Z < 0) Z = 0;
            if (Z >= VoxelCtZ) Z = VoxelCtZ - 1;

            ///
            if ((R.dx < 0 && X < Xend) || (R.dx >= 0 && X > Xend)) return;
            if ((R.dy < 0 && Y < Yend) || (R.dy >= 0 && Y > Yend)) return;
            if ((R.dz < 0 && Z < Zend) || (R.dz >= 0 && Z > Zend)) return;
            ///

            if (R.dx < 0)
            {
                OutX = -1;
                stepX = -1;
                tMaxX = (Voxels[X, Y, Z].Min_PT.x - temp_Origin.x) / R.dx;
                tDeltaX = VoxelDims.x / R.dx * stepX;
            }
            else
            {
                OutX = VoxelCtX;
                stepX = 1;
                tMaxX = (Voxels[X, Y, Z].Max_PT.x - temp_Origin.x) / R.dx;
                tDeltaX = VoxelDims.x / R.dx * stepX;
            }

            if (R.dy < 0)
            {
                OutY = -1;
                stepY = -1;
                tMaxY = (Voxels[X, Y, Z].Min_PT.y - temp_Origin.y) / R.dy;
                tDeltaY = VoxelDims.y / R.dy * stepY;
            }
            else
            {
                OutY = VoxelCtY;
                stepY = 1;
                tMaxY = (Voxels[X, Y, Z].Max_PT.y - temp_Origin.y) / R.dy;
                tDeltaY = VoxelDims.y / R.dy * stepY;
            }

            if (R.dz < 0)
            {
                OutZ = -1;
                stepZ = -1;
                tMaxZ = (Voxels[X, Y, Z].Min_PT.z - temp_Origin.z) / R.dz;
                tDeltaZ = VoxelDims.z / R.dz * stepZ;
            }
            else
            {
                OutZ = VoxelCtZ;
                stepZ = 1;
                tMaxZ = (Voxels[X, Y, Z].Max_PT.z - temp_Origin.z) / R.dz;
                tDeltaZ = VoxelDims.z / R.dz * stepZ;
            }

            do
            {
                //CheckReceivers_Octave(R, Sumlength, EndPt, X, Y, Z);
                CheckReceivers_Octave(R, EndPt, boxid, X, Y, Z);

                if (tMaxX < tMaxY)
                {
                    if (tMaxX < tMaxZ)
                    {
                        X += stepX;
                        if (X < 0 || X >= VoxelCtX)
                            return; /* outside grid */
                        tMaxX = tMaxX + tDeltaX;
                    }
                    else
                    {
                        Z += stepZ;
                        if (Z < 0 || Z >= VoxelCtZ)
                            return; /* outside grid */
                        tMaxZ = tMaxZ + tDeltaZ;
                    }
                }

                else
                {
                    if (tMaxY < tMaxZ)
                    {
                        Y += stepY;
                        if (Y < 0 || Y >= VoxelCtY)
                            return; /* outside grid */
                        tMaxY = tMaxY + tDeltaY;
                    }
                    else
                    {
                        Z += stepZ;
                        if (Z < 0 || Z >= VoxelCtZ)
                            return; /* outside grid */
                        tMaxZ = tMaxZ + tDeltaZ;
                    }
                }
            //} while (X != Xend && Y != Yend && Z != Zend);
            } while (X != Xend || Y != Yend || Z != Zend);
        }

        /// <summary>
        /// Directionality reporter.
        /// </summary>
        /// <param name="Octave">the octave band</param>
        /// <param name="q">the </param>
        /// <param name="Rec_Index"></param>
        /// <returns></returns>
        public override Vector Directions_Pos(int Octave, int q, int Rec_Index)
        {
            return Rec_List[Rec_Index].Recs.Directions_Pos(Octave, q);
        }

        /// <summary>
        /// Directionality reporter.
        /// </summary>
        /// <param name="Octave">the octave band</param>
        /// <param name="q">the </param>
        /// <param name="Rec_Index"></param>
        /// <returns></returns>
        public override Vector Directions_Neg(int Octave, int q, int Rec_Index)
        {
            return Rec_List[Rec_Index].Recs.Directions_Neg(Octave, q);
        }

        /// <summary>
        /// Get the mesh on which the map is based.
        /// </summary>
        /// <returns>The Mesh object.</returns>
        public Topology MapMesh()
        {
            return Map_Mesh;
        }

        /// <summary>
        /// Used after a multithreaded calculation to combine thread-local results.
        /// </summary>
        /// <param name="Rec_in">Thread-local results to be combined with this receiver.</param>
        public override void Combine_Clones(Receiver_Bank Rec_in)
        {
            PachMapReceiver Rec = (PachMapReceiver)Rec_in;
            //if (Rec.Rec_List[0].Recs.Directions(8,0).z = -1)
            for (int R = 0; R < Rec.Count; R++)
            {
                for (int oct = 0; oct < SWL.Length; oct++)
                {
                    for (int T = 0; T < Rec.Duration(); T++)
                    {
                        Rec_List[R].Combine_Sample(T, Rec.Rec_List[R].Energy(T, oct), Rec.Rec_List[R].Pressure_rms(T, oct), Rec.Rec_List[R].Directions_Pos(oct, T), Rec.Rec_List[R].Directions_Neg(oct, T), oct);
                    }
                }
            }
        }

        /// <summary>
        /// Returns the kind of data stored.
        /// </summary>
        /// <returns>string indicating what kind of data</returns>
        public string Data_Type()
        {
            return Rec_List[0].Recs.Type();
        }

        /// <summary>
        /// Specialized spherical receiver.
        /// </summary>
        [Serializable]
        public class Map_Receiver : Spherical_Receiver
        {
            public double Direct_Time;
            private readonly bool lineArrivalReference;
            bool Time1PtHistogram { get { return Recs.Energy[0].Length == 1; } }
            /// <summary>
            /// Use this constructor only for reading in data.
            /// </summary>
            /// <param name="Rec_Origin"></param>
            /// <param name="SourceCT"></param>
            /// <param name="Index"></param>
            /// <param name="SampleRate"></param>
            /// <param name="SampleCT"></param>
            /// <param name="Directional"></param>
            public Map_Receiver(Point Rec_Origin, Point Src_Origin, double Direct_Arrival_Time, double rho_c, int Index, int SampleRate, int SampleCT, bool Directional)
                : this(Rec_Origin, Src_Origin, Direct_Arrival_Time, rho_c, Index, SampleRate, SampleCT, Directional, false)
            { }

            public Map_Receiver(Point Rec_Origin, Point Src_Origin, double Direct_Arrival_Time, double rho_c, int Index, int SampleRate, int SampleCT, bool Directional, bool thirdOctave)
            {
                Rho_C = rho_c;
                Direct_Time = Direct_Arrival_Time;
                base.Origin = new Point(Rec_Origin.x, Rec_Origin.y, Rec_Origin.z);
                this.CO_Time = (double)SampleCT / (double)SampleRate;
                this.SampleRate = SampleRate;
                if (Directional)
                {
                    base.Recs = new Directional_Histogram(SampleRate, SampleCT, thirdOctave ? 24 : 8);
                }
                else
                {
                    base.Recs = new Histogram(SampleRate, SampleCT, thirdOctave ? 24 : 8);
                }
            }

            public Map_Receiver(double Diameter, int i, Hare.Geometry.Point Point, Source Src, double SoundSpeed, double rho, double[] Attenuation, int SampleRate_in, double COTime_in, uint BoxCt, bool Time1Pt, bool Directional)
            {
                Ray_ID = new int[BoxCt];
                CO_Time = COTime_in;
                SampleRate = SampleRate_in;
                Origin = Point;
                C_Sound = SoundSpeed;
                Atten = Attenuation;
                SizeMod = 1 / Math.PI;
                Origin = Point;
                Radius = Diameter * 0.5;
                Radius2 = Radius * Radius;
                this.Rho_C = rho * Sound_Speed;
                this.SizeMod = 1 / (Math.PI * Radius2);
                double Distance(Source source)
                {
                    Point position = source is LineSource line ? line.ClosestPoint(Origin, out _, out _) : source.Origin;
                    return (position - Origin).Length();
                }

                if (Src is SourceCluster cluster)
                {
                    lineArrivalReference = cluster.Sources.Any(source => source is LineSource);
                    if (lineArrivalReference) Direct_Time = cluster.Sources.Min(Distance) / C_Sound;
                }
                else
                {
                    lineArrivalReference = Src is LineSource;
                    Direct_Time = Distance(Src) / C_Sound;
                }

                if (Src.ThirdOctave)
                {
                    base.Recs = Directional ? (Histogram)new Directional_Histogram_ThirdOctave(SampleRate_in, Time1Pt ? 1 : (int)(COTime_in * SampleRate_in / 1000)) : new Histogram(SampleRate_in, Time1Pt ? 1 : (int)(COTime_in * SampleRate_in / 1000), 24);
                    return;
                }

                if (!Time1Pt)
                {
                    if (!Directional)
                    {
                        base.Recs = new Histogram(SampleRate_in, COTime_in);
                    }
                    else
                    {
                        base.Recs = new Directional_Histogram(SampleRate_in, COTime_in);
                    }
                }
                else
                {
                    base.Recs = Directional ? (Histogram)new Directional_Histogram(SampleRate_in, 1) : new Histogram_1Pt(SampleRate_in, COTime_in);
                }
            }

            public override double Energy(int Time, int oct)
            {
                return this.Recs.Energy[oct][Time];
            }

            /// <summary>
            /// This method checks a receiver for a ray using a Broadband Ray (these typically occur before rays are split in the Raytracing simulation.
            /// </summary>
            /// <param name="r">the ray.</param>
            /// <param name="endPt">The point at which the ray intersects the model after potential receiver intersection.</param>
            public override void CheckBroadbandRay(BroadRay r, Hare.Geometry.Point endPt)
            {
                double mx = r.x - Origin.x, my = r.y - Origin.y, mz = r.z - Origin.z;
                double b = Hare_math.Dot(mx, my, mz, r.dx, r.dy, r.dz);
                double c = Hare_math.Dot(mx, my, mz, mx, my, mz) - Radius2;
                if (c > 0 && b > 0) return;
                double discr = b * b - c;
                if (discr < 0) return;
                double t1 = -b - Math.Sqrt(discr);
                double t2 = -b + Math.Sqrt(discr);
                double t = (t1 + t2) / 2;
                if (t > 0 && t * t < SqDistance(endPt.x, endPt.y, endPt.z, r.x, r.y, r.z))
                {
                    double arrival = t / C_Sound + r.t_sum;
                    double raytime = arrival - Direct_Time;
                    double attenuationDistance = (lineArrivalReference ? arrival : raytime) * C_Sound;
                    foreach (int group in r.Freq_Bands)
                        for (int component = 0; component < (r.ThirdOctave ? 3 : 1); component++)
                        {
                            int band = r.ThirdOctave ? 3 * group + component : group;
                            double energy = r.Energy[band] * Math.Pow(10, -.1 * Atten[band] * attenuationDistance) * SizeMod * MediumLoss(r, band, t);
                            Recs.Add(Time1PtHistogram ? 0 : raytime, energy, -r.dx, -r.dy, -r.dz, Rho_C, band);
                            if (Reflection_Analysis_Data != null)
                            {
                                int sample = Time1PtHistogram ? 0 : (int)(raytime * Recs.SampleRate);
                                if (sample >= 0 && sample < Reflection_Analysis_Data[0][band].Length)
                                    lock (Reflection_Analysis_Data[0][band]) Reflection_Analysis_Data[0][band][sample] += energy;
                            }
                        }
                }
            }

            /// <summary>
            /// Checks receiver for an intersection with a ray 
            /// </summary>
            /// <param name="R">the ray.</param>
            /// <param name="endPt">The point at which the ray intersects the model after potential receiver intersection.</param>
            public override void CheckRay(OctaveRay R, Hare.Geometry.Point endPt)
            {
                double mx = R.x - Origin.x, my = R.y - Origin.y, mz = R.z - Origin.z;
                double b = Hare_math.Dot(mx, my, mz, R.dx, R.dy, R.dz);
                double c = Hare_math.Dot(mx, my, mz, mx, my, mz) - Radius2;
                if (c > 0 && b > 0) return;
                double discr = b * b - c;
                if (discr < 0) return;
                double t1 = -b - Math.Sqrt(discr);
                double t2 = -b + Math.Sqrt(discr);
                double t = (t1 + t2) / 2;
                if (t > 0 && t * t < SqDistance(endPt.x, endPt.y, endPt.z, R.x, R.y, R.z))
                {
                    double arrival = t / C_Sound + R.t_sum;
                    double raytime = arrival - Direct_Time;
                    double attenuationDistance = (lineArrivalReference ? arrival : raytime) * C_Sound;
                    if (R.BandCount > 1)
                    {
                        for (int cband = 0; cband < R.BandCount; cband++)
                        {
                            int band = R.BandStart + cband;
                            double energy = (R.Intensity * R.Fractions[cband]) * Math.Pow(10, -.1 * Atten[band] * attenuationDistance) * SizeMod * MediumLoss(R, band, t);
                            Recs.Add(Time1PtHistogram ? 0 : raytime, energy, -R.dx, -R.dy, -R.dz, Rho_C, band);
                            int kind = R.IsSpecular ? (R.WasScattered ? 2 : 0) : 1;
                            int sample = Time1PtHistogram ? 0 : (int)(raytime * Recs.SampleRate);
                            if (Reflection_Analysis_Data != null && sample >= 0 && sample < Reflection_Analysis_Data[kind][band].Length)
                                lock (Reflection_Analysis_Data[kind][band]) Reflection_Analysis_Data[kind][band][sample] += energy;
                        }
                        return;
                    }
                    double energyOctave = R.Intensity * Math.Pow(10, -.1 * Atten[R.Octave] * attenuationDistance) * SizeMod * MediumLoss(R, R.Octave, t);
                    Recs.Add(Time1PtHistogram ? 0 : raytime, energyOctave, -R.dx, -R.dy, -R.dz, Rho_C, R.Octave);// / (1.33333333333333 * Math.PI * Min_Radius2 * Min_Radius), EndPt - R.Origin, R.Octave);//R.Scat_Mod * // - Direct_Time
                    int kindOctave = R.IsSpecular ? (R.WasScattered ? 2 : 0) : 1;
                    int sampleOctave = Time1PtHistogram ? 0 : (int)(raytime * Recs.SampleRate);
                    if (Reflection_Analysis_Data != null && sampleOctave >= 0 && sampleOctave < Reflection_Analysis_Data[kindOctave][R.Octave].Length)
                        lock (Reflection_Analysis_Data[kindOctave][R.Octave]) Reflection_Analysis_Data[kindOctave][R.Octave][sampleOctave] += energyOctave;
                }
            }
        }
    }
}
