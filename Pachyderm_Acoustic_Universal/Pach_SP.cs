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
using System.IO;
using System.IO.MemoryMappedFiles;
using System.Numerics;
using FFTWSharp;
using System.Linq;
using MathNet.Numerics.Statistics;
using System.ComponentModel.Design.Serialization;
using Pachyderm_Acoustic.Utilities;
using Pachyderm_Acoustic.Environment;
using Pachyderm_Acoustic.Pach_Graphics;
using System.Drawing.Printing;
using System.Threading.Tasks;
using System.Runtime.CompilerServices;
using Eto.Forms;

namespace Pachyderm_Acoustic
{
    namespace Audio
    {
        public partial class Pach_SP
        {
            static System.Threading.Semaphore S = new System.Threading.Semaphore(1, 1);
            //For all standard 16384 sample FFTs...
            static fftw_complexarray[] FFT_ArrayIn16384;
            static fftw_complexarray[] FFT_ArrayOut16384;
            static fftw_plan[] FFT_Plan16384;
            static object[] fftlock16384;
            static fftw_complexarray[] IFFT_ArrayIn16384;
            static fftw_complexarray[] IFFT_ArrayOut16384;
            static fftw_plan[] IFFT_Plan16384;
            static object[] ifftlock16384;

            //For all others...
            static fftw_complexarray[] FFT_ArrayIn;
            static fftw_complexarray[] FFT_ArrayOut;
            static fftw_plan[] FFT_Plan;
            static object[] fftlock;
            static fftw_complexarray[] IFFT_ArrayIn;
            static fftw_complexarray[] IFFT_ArrayOut;
            static fftw_plan[] IFFT_Plan;
            static object[] ifftlock;
            // FFTW plan creation/destruction is serialized; execution uses the existing slot locks.
            static readonly object planlock = new object();
            static readonly System.Collections.Concurrent.ConcurrentDictionary<(int Band, int Fs, int Length, bool Third), Lazy<Complex[]>> bandpassFilters = new System.Collections.Concurrent.ConcurrentDictionary<(int, int, int, bool), Lazy<Complex[]>>();

            //Persistent Filter settings
            public static DSP_System Filter;

            /// <summary>
            /// A function used to describe the relationship between the ends of a raised 
            /// cosine filter and the amount of spill into a neighboring octave band.
            /// </summary>
            static MathNet.Numerics.Interpolation.CubicSpline RCos_Integral;

            public static void Initialize_FFTW()
            {
                int proc = System.Environment.ProcessorCount;
                FFT_ArrayIn16384 = new fftw_complexarray[proc];
                FFT_ArrayOut16384 = new fftw_complexarray[proc];
                FFT_Plan16384 = new fftw_plan[proc];
                fftlock16384 = new object[proc];

                IFFT_ArrayIn16384 = new fftw_complexarray[proc];
                IFFT_ArrayOut16384 = new fftw_complexarray[proc];
                IFFT_Plan16384 = new fftw_plan[proc];
                ifftlock16384 = new object[proc];

                FFT_ArrayIn = new fftw_complexarray[proc];
                FFT_ArrayOut = new fftw_complexarray[proc];
                FFT_Plan = new fftw_plan[proc];
                fftlock = new object[proc];
                IFFT_ArrayIn = new fftw_complexarray[proc];
                IFFT_ArrayOut = new fftw_complexarray[proc];
                IFFT_Plan = new fftw_plan[proc];
                ifftlock = new object[proc];

                for (int i = 0; i < proc; i++)
                {
                    FFT_ArrayIn16384[i] = new fftw_complexarray(16384);
                    FFT_ArrayOut16384[i] = new fftw_complexarray(16384);
                    FFT_Plan16384[i] = fftw_plan.dft_1d(16384, FFT_ArrayIn16384[i], FFT_ArrayOut16384[i], fftw_direction.Forward, fftw_flags.Estimate);
                    fftlock16384[i] = new object();
                    IFFT_ArrayIn16384[i] = new fftw_complexarray(16384);
                    IFFT_ArrayOut16384[i] = new fftw_complexarray(16384);
                    IFFT_Plan16384[i] = fftw_plan.dft_1d(16384, IFFT_ArrayIn16384[i], IFFT_ArrayOut16384[i], fftw_direction.Backward, fftw_flags.Estimate);
                    ifftlock16384[i] = new object();
                    fftlock[i] = new object();
                    ifftlock[i] = new object();
                }

                Initialize_filter_functions();
            }

            public abstract class DSP_System
            {
                public abstract double[] Signal(double[] OctavePressure, int SampleFrequency, int LengthStartToFinish, int Threadid);
                public abstract double[] Transfer_Function(double[] OctavePressure, int SampleFrequency, int LengthStartToFinish, int Threadid);
                public abstract double[] Response(double[] Spectrum, int SampleFrequency, int Threadid);
                public abstract Complex[] Spectrum(double[] Octave_Pessure, int SampleFrequency, int LengthStartToFinish, int Threadid);
            }

            /// <summary>Apply source steering and a fractional placement delay to an existing response.
            /// Delays are in seconds and must be nonnegative after removing the common source latency.</summary>
            public static double[] Fractional_Delay(double[] response, double[] delays, double fractionSeconds, int sampleFrequency, int threadid)
            {
                if (response == null || response.Length == 0) return response;
                if (sampleFrequency <= 0 || double.IsNaN(fractionSeconds) || double.IsInfinity(fractionSeconds) || fractionSeconds < 0)
                    throw new ArgumentOutOfRangeException(nameof(fractionSeconds));
                if (delays == null) delays = new double[] { 0 };
                if ((delays.Length != 1 && delays.Length != 8 && delays.Length != 24) ||
                    delays.Any(value => double.IsNaN(value) || double.IsInfinity(value) || value < 0))
                    throw new ArgumentException("Expected one, eight, or twenty-four finite nonnegative delays.", nameof(delays));
                double maximum = delays.Max() + fractionSeconds;
                if (maximum == 0) return response;
                int samples = checked(response.Length + (int)Math.Ceiling(maximum * sampleFrequency) + 1);
                int length = 1;
                while (length < samples) length = checked(length * 2);
                double[] padded = new double[length];
                Array.Copy(response, padded, response.Length);
                Complex[] spectrum = FFT_General(padded, threadid);
                double[] centers = delays.Length == 24 ? Utilities.AcousticalMath.ThirdOctaveCenters() : Utilities.AcousticalMath.OctaveCenters();
                int band = 0;
                for (int bin = 0; bin <= length / 2; bin++)
                {
                    double frequency = bin * (double)sampleFrequency / length;
                    while (delays.Length > 1 && band + 1 < delays.Length && frequency > Math.Sqrt(centers[band] * centers[band + 1])) band++;
                    double delay = fractionSeconds + delays[delays.Length == 1 ? 0 : band];
                    spectrum[bin] *= Complex.FromPolarCoordinates(1, -2 * Math.PI * frequency * delay);
                    if (bin == 0 || bin == length / 2) spectrum[bin] = new Complex(spectrum[bin].Real, 0);
                    else spectrum[length - bin] = Complex.Conjugate(spectrum[bin]);
                }
                double[] output = IFFT_Real_General(spectrum, threadid);
                Scale(ref output);
                return output;
            }

            public class Minimum_Phase_System : DSP_System
            {
                public override double[] Signal(double[] OctavePressure, int SampleFrequency, int LengthStartToFinish, int Threadid)
                {
                    return Pach_SP.Minimum_Phase_Signal(OctavePressure, SampleFrequency, LengthStartToFinish, Threadid);
                }

                public override double[] Transfer_Function(double[] OctavePressure, int SampleFrequency, int LengthStartToFinish, int Threadid)
                {
                    double[] m_spec = Pach_SP.Magnitude_Filter(OctavePressure, SampleFrequency, LengthStartToFinish, Threadid);
                    return Pach_SP.Minimum_Phase_Response(m_spec, SampleFrequency, Threadid);
                }

                public override double[] Response(double[] Spectrum, int SampleFrequency, int Threadid)
                {
                    return Pach_SP.Minimum_Phase_Response(Spectrum, SampleFrequency, Threadid);
                }

                public override Complex[] Spectrum(double[] Octave_Pessure, int SampleFrequency, int LengthStartToFinish, int Threadid)
                {
                    return Minimum_Phase_Spectrum(Octave_Pessure, SampleFrequency, LengthStartToFinish, Threadid);
                }
            }

            public class Linear_Phase_System : DSP_System
            {
                public override double[] Signal(double[] OctavePressure, int SampleFrequency, int LengthStartToFinish, int Threadid)
                {
                    return Pach_SP.Linear_Phase_Signal(OctavePressure, SampleFrequency, LengthStartToFinish, Threadid);
                }

                public override double[] Transfer_Function(double[] OctavePressure, int SampleFrequency, int LengthStartToFinish, int Threadid)
                {
                    double[] m_spec = Pach_SP.Magnitude_Filter(OctavePressure, SampleFrequency, LengthStartToFinish, Threadid);
                    double[] response = Pach_SP.Linear_Phase_Response(m_spec, SampleFrequency, Threadid);
                    //Enhanced_Cosine_Window(ref response, SampleFrequency);
                    //Raised_Cosine_Window(ref response);
                    Adaptive_RCosine_Window(ref response, SampleFrequency);
                    return response;
                }

                public override double[] Response(double[] Spectrum, int SampleFrequency, int Threadid)
                {
                    return Pach_SP.Linear_Phase_Response(Spectrum, SampleFrequency, Threadid);
                }

                public override Complex[] Spectrum(double[] Octave_Pessure, int SampleFrequency, int LengthStartToFinish, int Threadid)
                {
                    return Linear_Phase_Spectrum(Octave_Pessure, SampleFrequency, LengthStartToFinish, Threadid);
                }
            }

            public static void Initialize_filter_functions()
            {
                int n = 100;
                double[] A = new double[n];
                double[] ph = new double[n];

                for (int i = 0; i < 100; i++)
                {
                    ph[i] = Math.PI / 2 * i;
                    A[i] = 0.25 * (ph[i] - Math.Cos(ph[i])) / (Math.PI * 2);
                }

                RCos_Integral = MathNet.Numerics.Interpolation.CubicSpline.InterpolateAkima(A, ph);
            }

            public static void Raised_Cosine_Window(ref double[] h)
            {
                if (h == null || h.Any(v => double.IsNaN(v) || double.IsInfinity(v))) throw new ArgumentException("Window input must contain finite samples.", nameof(h));
                double sum_before = 0;
                double sum_after = 0;

                int div = 4;

                int idl = (div / 2 - 1) * h.Length / div;
                int idu = (div / 2 + 1) * h.Length / div;

                for (int i = 0; i < idl; i++)
                {
                    h[i] = 0;
                }

                for (int i = idu; i < h.Length; i++)
                {
                    h[i] = 0;
                }

                for (int i = idl; i < idu; i++)
                {
                    sum_before += h[i] * h[i];
                    double weight = (-Math.Cos(((double)(i - idl) / (2 * h.Length / div)) * 2 * Math.PI) + 1) * .5;
                    h[i] *= weight;
                    sum_after += h[i] * h[i];
                }

                if (double.IsNaN(sum_before) || double.IsInfinity(sum_before) || double.IsNaN(sum_after) || double.IsInfinity(sum_after)) throw new ArithmeticException("Window energy is not finite.");
                if (sum_after == 0) return;
                double factor = Math.Sqrt(sum_before / sum_after);
                if (double.IsInfinity(factor)) throw new ArithmeticException("Window normalization overflowed.");
                for (int i = 0; i < h.Length; i++) h[i] *= factor;
            }

            public static void Raised_HCosine_Window(ref double[] h)
            {
                if (h == null || h.Any(v => double.IsNaN(v) || double.IsInfinity(v))) throw new ArgumentException("Window input must contain finite samples.", nameof(h));
                double sum_before = 0;
                double sum_after = 0;

                for (int i = 0; i < h.Length; i++)
                {
                    sum_before += h[i] * h[i];
                    double weight = i < h.Length / 2 ? (Math.Cos((1 - Math.Pow(1 - ((double)i / h.Length / 2), 1)) * Math.PI) + 1) * .5 : 0;
                    h[i] *= weight;
                    sum_after += h[i] * h[i];
                }

                if (double.IsNaN(sum_before) || double.IsInfinity(sum_before) || double.IsNaN(sum_after) || double.IsInfinity(sum_after)) throw new ArithmeticException("Window energy is not finite.");
                if (sum_after == 0) return;
                double factor = Math.Sqrt(sum_before / sum_after);
                if (double.IsInfinity(factor)) throw new ArithmeticException("Window normalization overflowed.");
                for (int i = 0; i < h.Length; i++) h[i] *= factor;
            }

            public static void Adaptive_RCosine_Window(ref double[] h, int sampleRate)
            {
                if (h == null || h.Any(v => double.IsNaN(v) || double.IsInfinity(v))) throw new ArgumentException("Window input must contain finite samples.", nameof(h));
                double sum_before = 0;
                double sum_after = 0;

                // Adaptive window based on frequency content
                double lowestFreq = 31.25; // Hz
                int minTransitionWidth = (int)(sampleRate / lowestFreq); // One cycle of lowest frequency

                // Use gentler fade-in/out with more preserved content
                int div = 8; // Less aggressive than 4
                int preservedCenter = (int)(h.Length * 0.5); // Preserve 75% in the center

                int idl = (h.Length - preservedCenter) / 2;
                int idu = idl + preservedCenter;

                // Ensure transition is at least one cycle of lowest frequency
                idl = Math.Min(idl, minTransitionWidth);
                idu = Math.Max(idu, h.Length - minTransitionWidth);

                // Apply a gentle fade-in
                for (int i = 0; i < idl; i++)
                {
                    sum_before += h[i] * h[i];
                    // Use half-cosine window for smoother transition
                    double weight = 0.5 * (1.0 - Math.Cos(Math.PI * i / idl));
                    h[i] *= weight;
                    sum_after += h[i] * h[i];
                }

                // Middle section remains unchanged
                for (int i = idl; i < idu; i++)
                {
                    sum_before += h[i] * h[i];
                    sum_after += h[i] * h[i];
                }

                // Apply a gentle fade-out
                for (int i = idu; i < h.Length; i++)
                {
                    sum_before += h[i] * h[i];
                    double weight = 0.5 * (1.0 + Math.Cos(Math.PI * (i - idu) / (h.Length - idu)));
                    h[i] *= weight;
                    sum_after += h[i] * h[i];
                }

                // Energy preservation
                if (double.IsNaN(sum_before) || double.IsInfinity(sum_before) || double.IsNaN(sum_after) || double.IsInfinity(sum_after)) throw new ArithmeticException("Window energy is not finite.");
                if (sum_after == 0) return;
                double factor = Math.Sqrt(sum_before / sum_after);
                if (double.IsInfinity(factor)) throw new ArithmeticException("Window normalization overflowed.");
                for (int i = 0; i < h.Length; i++) h[i] *= factor;
            }

            public static double[] MaximumLengthSequence(int length)
            {
                if (length <= 0) return Array.Empty<double>();

                double[] output = new double[length];
                uint lfsr = 1u;
                const uint tapMask = (1u << 30) | (1u << 27);

                for (int n = 0; n < length; n++)
                {
                    output[n] = (lfsr & 1u) != 0 ? -1.0 : 1.0;
                    uint lsb = lfsr & 1u;
                    lfsr = (lfsr >> 1) ^ (lsb == 0 ? 0u : tapMask);
                }

                return output;
            }
            public static double[] MLS_Reverb(double length_s, double[] RT, int sampling_frequency, double[] magnitude)
            {
                double[] MLS = MaximumLengthSequence((int)(length_s * sampling_frequency));
                double[] signal = new double[MLS.Length];
                double[] output = new double[MLS.Length];
                for (int oct = 0; oct < 8; oct++)
                {
                    signal = FIR_Bandpass(MLS, oct, sampling_frequency, 0);
                    for (int i = 0; i < signal.Length; i++)
                    {
                        double slope = Math.Pow(10, ((-60d / RT[oct]) * ((double)i / sampling_frequency)) / 20);
                        output[i] += magnitude[oct] * signal[i] * slope;
                    }
                }
                return output;
            }

            public static double[] FIR_Third_Bandpass(double[] h, int octave_index, int Sample_Freq, int thread)
            {
                int length = h.Length;

                if (length != 16384)
                {
                    Array.Resize(ref h, (int)Math.Pow(2, Math.Ceiling(Math.Log(h.Length, 2)) + 1));
                }

                double ctr = Utilities.AcousticalMath.ThirdOctaveCenters()[octave_index];
                double freq_l = ctr / Math.Pow(2, 1.0 / 6);
                double freq_u = ctr * Math.Pow(2, 1.0 / 6);
                //int idl = (int)Math.Round((h.Length * freq_l) / (Sample_Freq));
                //int idu = (int)Math.Round((h.Length * freq_u) / (Sample_Freq));

                //(double[] A, double[] B) = MathNet.Filtering.Butterworth.IirCoefficients.BandPass(freq_l * .8/22050d, freq_l/22050d, freq_u/22050d, freq_u / 0.8/22050d, .1, 100);
                //Complex[] Ac = new Complex[A.Length], Bc = new Complex[B.Length];
                //for (int i = 0; i < A.Length; i++) Ac[i] = new Complex(A[i],0);
                //for (int i = 0; i < B.Length; i++) Bc[i] = new Complex(B[i], 0);
                //Complex[] magspec = Pach_SP.IIR_Design.AB_FreqResponse(Bc.ToList(), Ac.ToList(), freq);
                //Complex[] magspec = Pach_SP.IIR_Design.Butter_FreqResponse(freq, 10, freq_l, freq_u);
                //double[] magspec = Pach_SP.IIR_Design.Butter_FreqResponse(105, freq_l, freq_u, Sample_Freq,h.Length);
                int fftLength = h.Length;

                /////////////Use Zero Phase Bandpass//////////////////////
                //Array.Resize(ref magspec, h.Length / 2);
                Func<Complex[]> coefficients = () => Mirror_Spectrum(Pach_SP.IIR_Design.Butter_FreqResponse(105, freq_l, freq_u, Sample_Freq, fftLength));
                // Retain the small direct-sound kernels, not spectra for long auralization signals.
                Complex[] filter = fftLength <= 65536 ? bandpassFilters.GetOrAdd((octave_index, Sample_Freq, fftLength, true), key => new Lazy<Complex[]>(coefficients)).Value : coefficients();

                //double[] f_r = new double[filter.Length];
                //double[] f_i = new double[filter.Length];
                //double[] f_m = new double[filter.Length];

                //for (int i = 0; i < filter.Length; i++) { f_r[i] = filter[i].Real; f_i[i] = filter[i].Imaginary; f_m[i] = filter[i].Magnitude; }

                /////////////Minimum Phase Bandpass///////////////////////
                //double[] response = Minimum_Phase_Response(magspec, 44100, 0);
                //filter = FFT_General(response, 0);

                //Convolve signal with Bandpass Filter.
                Complex[] freq_h = FFT_General(h, thread);

                for (int i = 0; i < freq_h.Length; i++)
                {
                    freq_h[i] *= filter[i];
                }

                double[] h_oct = IFFT_Real_General(freq_h, thread);
                Scale(ref h_oct);

                Array.Resize(ref h_oct, length);

                return h_oct;
            }

            public static double[] FIR_Bandpass(double[] h, int octave_index, int Sample_Freq, int thread)
            {
                int length = h.Length;

                if (length != 16384)
                {
                    Array.Resize(ref h, (int)Math.Pow(2, Math.Ceiling(Math.Log(h.Length, 2)) + 1));
                }

                double ctr = 62.5 * Math.Pow(2, octave_index);
                double freq_l = ctr / Utilities.Numerics.rt2;//1.l25*
                double freq_u = ctr * Utilities.Numerics.rt2;//0.75*
                //int idl = (int)Math.Round((h.Length * freq_l) / (Sample_Freq));
                //int idu = (int)Math.Round((h.Length * freq_u) / (Sample_Freq));

                //(double[] A, double[] B) = MathNet.Filtering.Butterworth.IirCoefficients.BandPass(freq_l * .8/22050d, freq_l/22050d, freq_u/22050d, freq_u / 0.8/22050d, .1, 100);
                //Complex[] Ac = new Complex[A.Length], Bc = new Complex[B.Length];
                //for (int i = 0; i < A.Length; i++) Ac[i] = new Complex(A[i],0);
                //for (int i = 0; i < B.Length; i++) Bc[i] = new Complex(B[i], 0);
                //Complex[] magspec = Pach_SP.IIR_Design.AB_FreqResponse(Bc.ToList(), Ac.ToList(), freq);
                //Complex[] magspec = Pach_SP.IIR_Design.Butter_FreqResponse(freq, 10, freq_l, freq_u);
                //double[] magspec = Pach_SP.IIR_Design.Butter_FreqResponse(105, freq_l, freq_u, Sample_Freq,h.Length);
                int fftLength = h.Length;

                /////////////Use Zero Phase FIR Bandpass//////////////////////
                Func<Complex[]> coefficients = () => Mirror_Spectrum(Pach_SP.IIR_Design.Butter_FreqResponse(180, freq_l, freq_u, Sample_Freq, fftLength));
                Complex[] filter = fftLength <= 65536 ? bandpassFilters.GetOrAdd((octave_index, Sample_Freq, fftLength, false), key => new Lazy<Complex[]>(coefficients)).Value : coefficients();

                //Convolve signal with Bandpass Filter.
                Complex[] freq_h = FFT_General(h, thread);

                for (int i = 0; i < freq_h.Length; i++)
                {
                    freq_h[i] *= filter[i];
                }

                double[] h_oct = IFFT_Real_General(freq_h, thread);
                Scale(ref h_oct);

                Array.Resize(ref h_oct, length);

                return h_oct;
            }

            public static double[] FIR_Bandpass(double[] h, double freqLow, double freqHigh, int Sample_Freq, int thread)
            {
                int length = h.Length;
                if (length != 4096)
                    Array.Resize(ref h, (int)Math.Pow(2, Math.Ceiling(Math.Log(h.Length, 2)) + 1));

                double[] magspec = Pach_SP.IIR_Design.Butter_FreqResponse(105, freqLow, freqHigh, Sample_Freq, h.Length / 2);
                System.Numerics.Complex[] filter = Mirror_Spectrum(magspec);

                Complex[] freq_h = FFT_General(h, thread);
                for (int i = 0; i < freq_h.Length; i++)
                    freq_h[i] *= filter[i];

                double[] h_filt = IFFT_Real_General(freq_h, thread);
                Scale(ref h_filt);
                Array.Resize(ref h_filt, length);

                return h_filt;
            }

            /// <summary>
            /// Applies ISO 9613-1 air attenuation to a time-domain signal,
            /// using a progressive, artifact-free frequency-domain approach.
            /// Each time sample is attenuated according to its propagation distance (t * c).
            /// This is the physically correct solution for IRs.
            /// </summary>
            /// <param name="h">Input time-domain signal (impulse response).</param>
            /// <param name="Sample_Freq">Sampling frequency in Hz.</param>
            /// <param name="Temp_Celsius">Air temperature in degrees Celsius.</param>
            /// <param name="Humidity_Percent">Relative humidity in percent (e.g. 50).</param>
            /// <param name="StaticPressure_kPa">Static atmospheric pressure in kPa (default 101.325).</param>
            /// <param name="thread">Thread index for FFT operations.</param>
            /// <returns>The signal with progressive atmospheric absorption applied.</returns>
            public static double[] FIR_AirAttenuation(double[] h, int Sample_Freq, double Temp_Celsius, double Humidity_Percent, double StaticPressure_kPa, int thread)
            {
                if (h == null || h.Length == 0) return h;

                int N = h.Length;
                int fftLen = 1;
                while (fftLen < N) fftLen <<= 1; // next power of 2 for FFT

                double c_sound = Utilities.AcousticalMath.SoundSpeed(Temp_Celsius);
                double Tk = Temp_Celsius + 273.15;

                int specLen = fftLen / 2 + 1;
                double[] freq = new double[specLen];
                for (int i = 0; i < specLen; i++)
                    freq[i] = (double)i * Sample_Freq / fftLen;

                // ISO 9613-1 attenuation in dB/m for each bin
                double[] alpha = Pachyderm_Acoustic.Environment.Medium_Properties.ISO9613_1_attencoef(freq, Tk, StaticPressure_kPa, Humidity_Percent);

                // Per-sample attenuation factor for each bin
                double[] g = new double[specLen];
                double ds = c_sound / Sample_Freq;
                for (int i = 0; i < specLen; i++)
                    g[i] = Math.Exp(-0.1151 * alpha[i] * ds);

                // FFT of input (zero-padded)
                double[] h_padded = new double[fftLen];
                Array.Copy(h, h_padded, N);
                Complex[] H = FFT_General(h_padded, thread);

                // Prepare output
                double[] y = new double[N];

                // For each frequency bin, apply progressive attenuation and sum contributions
                for (int k = 0; k < specLen; k++)
                {
                    double mag = H[k].Magnitude / fftLen;
                    double phase = H[k].Phase;

                    double gk = g[k];
                    double amp = mag;
                    double cosw = Math.Cos(2 * Math.PI * k / fftLen);
                    double sinw = Math.Sin(2 * Math.PI * k / fftLen);
                    double re = Math.Cos(phase);
                    double im = Math.Sin(phase);

                    double real = amp * re;
                    double imag = amp * im;

                    double prev_re = real;
                    double prev_im = imag;

                    for (int n = 0; n < N; n++)
                    {
                        y[n] += prev_re;

                        double next_re = gk * (prev_re * cosw - prev_im * sinw);
                        double next_im = gk * (prev_re * sinw + prev_im * cosw);
                        prev_re = next_re;
                        prev_im = next_im;
                    }

                    if (k > 0 && k < fftLen / 2)
                    {
                        double mag2 = H[fftLen - k].Magnitude / fftLen;
                        double phase2 = H[fftLen - k].Phase;
                        double re2 = Math.Cos(phase2);
                        double im2 = Math.Sin(phase2);

                        double real2 = mag2 * re2;
                        double imag2 = mag2 * im2;

                        double prev_re2 = real2;
                        double prev_im2 = imag2;

                        for (int n = 0; n < N; n++)
                        {
                            y[n] += prev_re2;

                            // The conjugate bin rotates at -w, preserving the original time direction.
                            double next_re2 = gk * (prev_re2 * cosw + prev_im2 * sinw);
                            double next_im2 = gk * (-prev_re2 * sinw + prev_im2 * cosw);
                            prev_re2 = next_re2;
                            prev_im2 = next_im2;
                        }
                    }
                }

                return y;
            }

            public static double[] Filter2Signal(double[] Filter_in, double[] OctaveSWL, int SampleFrequency, int threadid)
            {
                double[] octave_Pressure = new double[OctaveSWL.Length];
                for (int i = 0; i < OctaveSWL.Length; i++) octave_Pressure[i] = Math.Pow(10, (OctaveSWL[i]) / 20); //Math.Pow(10,(SWL[5] - SWL[i])/20);

                int length = 16384;
                double[] pulse = (Audio.Pach_SP.Filter is Audio.Pach_SP.Linear_Phase_System) ? Audio.Pach_SP.Minimum_Phase_Signal(octave_Pressure, SampleFrequency, length, threadid) : Audio.Pach_SP.Linear_Phase_Signal_Centered(octave_Pressure, SampleFrequency, length, threadid);//
                double rt512 = Math.Sqrt(512);
                for (int i = 0; i < pulse.Length; i++) pulse[i] /= rt512; //Math.Sqrt(2);
                //pulse = pulse.Reverse().ToArray();
                //Raised_HCosine_Window(ref pulse);// new double[pulse.Length / 2];
                //Array.Resize(ref pulse2, 4096);
                //for (int i = 0; i < pulse.Length / 2; i++) pulse2[i] = pulse[pulse.Length / 2 - 1 + i];
                //pulse2 = pulse2.Reverse().ToArray();
                double[] Signal = FFT_Convolution_double(Filter_in, pulse, threadid);
                int qw = pulse.Length / 4;
                if (Audio.Pach_SP.Filter is Audio.Pach_SP.Minimum_Phase_System) for (int i = qw; i < Signal.Length; i++) Signal[i - qw] = Signal[i];
                Array.Resize(ref Signal, Filter_in.Length);
                return Signal;
            }

            public static double[] FIR_Lowpass(double[] h, int octave_index, int Sample_Freq, int thread)
            {
                double ctr = 62.5 * Math.Pow(2, octave_index);
                double freq_c = ctr * Utilities.Numerics.rt2;
                return FIR_Lowpass(h, freq_c, Sample_Freq, thread);
            }

            public static double[] FIR_Third_Lowpass(double[] h, int third_octave_index, int Sample_Freq, int thread)
            {
                double ctr = Utilities.AcousticalMath.ThirdOctaveCenters()[third_octave_index];
                double freq_c = 1.09 * ctr * Utilities.Numerics.rt2;
                return FIR_Lowpass(h, freq_c, Sample_Freq, thread);
            }

            public static double[] FIR_Lowpass(double[] h, double freq_c, int Sample_Freq, int thread)
            {
                int length = h.Length;

                if (length != 16384)
                {
                    Array.Resize(ref h, (int)Math.Pow(2, Math.Ceiling(Math.Log(h.Length, 2)) + 1));
                }

                double[] magspec = new double[h.Length / 2];
                double w_c = Utilities.Numerics.PiX2 * freq_c;

                for (int i = 0; i < magspec.Length; i++)
                {
                    double w_f = Utilities.Numerics.PiX2 * i * Sample_Freq / h.Length;
                    magspec[i] = 1.0 / Math.Sqrt(1 + Math.Pow(w_f / w_c, 2 * 180));
                }

                System.Numerics.Complex[] filter = Mirror_Spectrum(magspec);

                Complex[] freq_h = FFT_General(h, thread);

                for (int i = 0; i < freq_h.Length; i++)
                {
                    freq_h[i] *= filter[i];
                }

                double[] h_filt = IFFT_Real_General(freq_h, thread);
                Scale(ref h_filt);

                Array.Resize(ref h_filt, length);

                return h_filt;
            }

            public static double[] FIR_Highpass(double[] h, int octave_index, int Sample_Freq, int thread)
            {
                double ctr = 62.5 * Math.Pow(2, octave_index);
                double freq_c = ctr / Utilities.Numerics.rt2;
                return FIR_Highpass(h, freq_c, Sample_Freq, thread);
            }

            public static double[] FIR_Third_Highpass(double[] h, int third_octave_index, int Sample_Freq, int thread)
            {
                double ctr = Utilities.AcousticalMath.ThirdOctaveCenters()[third_octave_index];
                double freq_c = 0.92 * ctr / Utilities.Numerics.rt2;
                return FIR_Highpass(h, freq_c, Sample_Freq, thread);
            }

            public static double[] FIR_Highpass(double[] h, double freq_c, int Sample_Freq, int thread)
            {
                int length = h.Length;

                if (length != 16384)
                {
                    Array.Resize(ref h, (int)Math.Pow(2, Math.Ceiling(Math.Log(h.Length, 2)) + 1));
                }

                double[] magspec = new double[h.Length / 2];
                double w_c = Utilities.Numerics.PiX2 * freq_c;
                double max = 0;

                for (int i = 0; i < magspec.Length; i++)
                {
                    double w_f = Utilities.Numerics.PiX2 * i * Sample_Freq / h.Length;
                    if (w_f < 1e-30)
                    {
                        magspec[i] = 0;
                    }
                    else
                    {
                        magspec[i] = 1.0 / Math.Sqrt(1 + Math.Pow(w_c / w_f, 2 * 180));
                    }
                    max = max > magspec[i] ? max : magspec[i];
                }
                if (max > 0) for (int i = 0; i < magspec.Length; i++) magspec[i] /= max;

                System.Numerics.Complex[] filter = Mirror_Spectrum(magspec);

                Complex[] freq_h = FFT_General(h, thread);

                for (int i = 0; i < freq_h.Length; i++)
                {
                    freq_h[i] *= filter[i];
                }

                double[] h_filt = IFFT_Real_General(freq_h, thread);
                Scale(ref h_filt);

                Array.Resize(ref h_filt, length);

                return h_filt;
            }

            // threadid is a cache slot, not an operating-system thread ID.
            private static void Validate_FFT_Thread(int threadid, object[] threadLocks)
            {
                if (threadLocks == null) throw new InvalidOperationException("Initialize_FFTW must be called before using FFT operations.");
                if (threadid < 0 || threadid >= threadLocks.Length) throw new ArgumentOutOfRangeException(nameof(threadid), "FFT cache slot is outside the initialized range.");
            }

            public static System.Numerics.Complex[] FFT16384(double[] Signal, int threadid)
            {
                Validate_FFT_Thread(threadid, fftlock16384);
                if (Signal == null || Signal.Length == 0) throw new ArgumentException("FFT input must not be null or empty.", nameof(Signal));
                lock (fftlock16384[threadid])
                {
                    //FFTW.Net Setup//
                    FFT_ArrayIn16384[threadid].SetData(Signal);
                    FFT_Plan16384[threadid].Execute();
                    System.Numerics.Complex[] Out = FFT_ArrayOut16384[threadid].GetData_Complex();
                    return Out;
                }
            }

            public static double[] IFFT_Real16384(System.Numerics.Complex[] spectrum, int threadid)
            {
                Validate_FFT_Thread(threadid, ifftlock16384);
                if (spectrum == null || spectrum.Length == 0) throw new ArgumentException("FFT input must not be null or empty.", nameof(spectrum));
                lock (ifftlock16384[threadid])
                {
                    //FFTW.Net Setup//
                    IFFT_ArrayIn16384[threadid].SetData(spectrum);
                    IFFT_Plan16384[threadid].Execute();
                    double[] Out = IFFT_ArrayOut16384[threadid].GetData_Real();
                    return Out;
                }
            }

            public static Complex[] IFFT16384(System.Numerics.Complex[] spectrum, int threadid)
            {
                Validate_FFT_Thread(threadid, ifftlock16384);
                if (spectrum == null || spectrum.Length == 0) throw new ArgumentException("FFT input must not be null or empty.", nameof(spectrum));
                lock (ifftlock16384[threadid])
                {
                    //FFTW.Net Setup//
                    IFFT_ArrayIn16384[threadid].SetData(spectrum);
                    IFFT_Plan16384[threadid].Execute();
                    System.Numerics.Complex[] Out = IFFT_ArrayOut16384[threadid].GetData_Complex();
                    return Out;
                }
            }

            public static System.Numerics.Complex[] FFT_General(Complex[] Signal, int threadid)
            {
                Validate_FFT_Thread(threadid, fftlock);
                if (Signal == null || Signal.Length == 0) throw new ArgumentException("FFT input must not be null or empty.", nameof(Signal));
                lock (fftlock[threadid])
                {
                    if (FFT_Plan[threadid] == null || FFT_ArrayIn[threadid] == null || FFT_ArrayOut[threadid] == null || FFT_ArrayIn[threadid].Length != Signal.Length)
                    {
                        lock (planlock)
                        {
                            FFT_Plan[threadid]?.Dispose();
                            FFT_ArrayIn[threadid]?.Dispose();
                            FFT_ArrayOut[threadid]?.Dispose();

                            FFT_ArrayIn[threadid] = new fftw_complexarray(Signal.Length);
                            FFT_ArrayOut[threadid] = new fftw_complexarray(Signal.Length);
                            FFT_Plan[threadid] = fftw_plan.dft_1d(Signal.Length, FFT_ArrayIn[threadid], FFT_ArrayOut[threadid], fftw_direction.Forward, fftw_flags.Estimate);
                        }
                    }

                    FFT_ArrayIn[threadid].SetData(Signal);
                    FFT_Plan[threadid].Execute();

                    return FFT_ArrayOut[threadid].GetData_Complex();
                }
            }

            public static System.Numerics.Complex[] FFT_General(double[] Signal, int threadid)
            {
                Validate_FFT_Thread(threadid, fftlock);
                if (Signal == null || Signal.Length == 0) throw new ArgumentException("FFT input must not be null or empty.", nameof(Signal));
                if (Signal.Length == 16384) return FFT16384(Signal, threadid);
                lock (fftlock[threadid])
                {
                    if (FFT_Plan[threadid] == null || FFT_ArrayIn[threadid] == null || FFT_ArrayOut[threadid] == null || FFT_ArrayIn[threadid].Length != Signal.Length)
                    {
                        lock (planlock)
                        {
                            FFT_Plan[threadid]?.Dispose();
                            FFT_ArrayIn[threadid]?.Dispose();
                            FFT_ArrayOut[threadid]?.Dispose();

                            FFT_ArrayIn[threadid] = new fftw_complexarray(Signal.Length);
                            FFT_ArrayOut[threadid] = new fftw_complexarray(Signal.Length);
                            FFT_Plan[threadid] = fftw_plan.dft_1d(Signal.Length, FFT_ArrayIn[threadid], FFT_ArrayOut[threadid], fftw_direction.Forward, fftw_flags.Estimate);
                        }
                    }

                    FFT_ArrayIn[threadid].SetData(Signal);
                    FFT_Plan[threadid].Execute();

                    return FFT_ArrayOut[threadid].GetData_Complex();
                }
            }
            //public static System.Numerics.Complex[] FFT_General(double[] Signal, int threadid)
            //{
            //    lock (fftlock[threadid])
            //    {
            //        double[] Sig_complex = new double[Signal.Length * 2];
            //        for (int i = 0; i < Signal.Length; i++) Sig_complex[i * 2] = Signal[i];

            //        //FFTW.Net Setup//
            //        FFT_ArrayIn[threadid] = new fftw_complexarray(Sig_complex);
            //        FFT_ArrayOut[threadid] = new fftw_complexarray(Signal.Length);
            //        FFT_Plan[threadid] = fftw_plan.dft_1d(Signal.Length, FFT_ArrayIn[threadid], FFT_ArrayOut[threadid], fftw_direction.Forward, fftw_flags.Estimate);
            //        FFT_Plan[threadid].Execute();

            //        System.Numerics.Complex[] Out = FFT_ArrayOut[threadid].GetData_Complex();
            //        return Out;
            //    }
            //}

            public static double[] IFFT_Real_General(System.Numerics.Complex[] spectrum, int threadid)
            {
                Validate_FFT_Thread(threadid, ifftlock);
                if (spectrum == null || spectrum.Length == 0) throw new ArgumentException("FFT input must not be null or empty.", nameof(spectrum));
                if (spectrum.Length == 16384) return IFFT_Real16384(spectrum, threadid);
                lock (ifftlock[threadid])
                {
                    if (IFFT_Plan[threadid] == null || IFFT_ArrayIn[threadid] == null || IFFT_ArrayOut[threadid] == null || IFFT_ArrayIn[threadid].Length != spectrum.Length)
                    {
                        lock (planlock)
                        {
                            IFFT_Plan[threadid]?.Dispose();
                            IFFT_ArrayIn[threadid]?.Dispose();
                            IFFT_ArrayOut[threadid]?.Dispose();
                            IFFT_Plan[threadid] = null;
                            IFFT_ArrayIn[threadid] = null;
                            IFFT_ArrayOut[threadid] = null;

                            IFFT_ArrayIn[threadid] = new fftw_complexarray(spectrum.Length);
                            IFFT_ArrayOut[threadid] = new fftw_complexarray(spectrum.Length);
                            IFFT_Plan[threadid] = fftw_plan.dft_1d(spectrum.Length, IFFT_ArrayIn[threadid], IFFT_ArrayOut[threadid], fftw_direction.Backward, fftw_flags.Estimate);
                        }
                    }

                    IFFT_ArrayIn[threadid].SetData(spectrum);

                    IFFT_Plan[threadid].Execute();

                    double[] Out = IFFT_ArrayOut[threadid].GetData_Real();

                    return Out;
                }
            }

            public static Complex[] IFFT_General(System.Numerics.Complex[] spectrum, int threadid)
            {
                Validate_FFT_Thread(threadid, ifftlock);
                if (spectrum == null || spectrum.Length == 0) throw new ArgumentException("FFT input must not be null or empty.", nameof(spectrum));
                lock (ifftlock[threadid])
                {
                    if (IFFT_Plan[threadid] == null || IFFT_ArrayIn[threadid] == null || IFFT_ArrayOut[threadid] == null || IFFT_ArrayIn[threadid].Length != spectrum.Length)
                    {
                        lock (planlock)
                        {
                            IFFT_Plan[threadid]?.Dispose();
                            IFFT_ArrayIn[threadid]?.Dispose();
                            IFFT_ArrayOut[threadid]?.Dispose();
                            IFFT_Plan[threadid] = null;
                            IFFT_ArrayIn[threadid] = null;
                            IFFT_ArrayOut[threadid] = null;

                            IFFT_ArrayIn[threadid] = new fftw_complexarray(spectrum.Length);
                            IFFT_ArrayOut[threadid] = new fftw_complexarray(spectrum.Length);
                            IFFT_Plan[threadid] = fftw_plan.dft_1d(spectrum.Length, IFFT_ArrayIn[threadid], IFFT_ArrayOut[threadid], fftw_direction.Backward, fftw_flags.Estimate);
                        }
                    }

                    IFFT_ArrayIn[threadid].SetData(spectrum);

                    IFFT_Plan[threadid].Execute();

                    System.Numerics.Complex[] Out = IFFT_ArrayOut[threadid].GetData_Complex();

                    return Out;
                }
            }

            public static Complex[] Mirror_Spectrum(double[] spectrum)
            {
                //Mirror Spectrum
                Complex[] samplep = new Complex[spectrum.Length * 2];
                samplep[0] = spectrum[0];
                samplep[spectrum.Length] = spectrum[spectrum.Length - 1];
                for (int i = 1; i < spectrum.Length; i++)
                {
                    samplep[i] = spectrum[i];
                    samplep[samplep.Length - i] = spectrum[i];
                }
                return samplep;
            }

            public static Complex[] Mirror_Spectrum(Complex[] spectrum)
            {
                //Mirror Spectrum
                Complex[] samplep = new Complex[spectrum.Length * 2];
                samplep[0] = spectrum[0];
                samplep[spectrum.Length] = spectrum[spectrum.Length - 1];
                for (int i = 1; i < spectrum.Length; i++)
                {
                    samplep[i] = spectrum[i];
                    samplep[samplep.Length - i] = Complex.Conjugate(spectrum[i]);
                }
                return samplep;
            }

            /// <summary>
            /// Standard resampling algorithm...
            /// </summary>
            /// <param name="Input">input signal</param>
            /// <param name="inputFS">input sampling frequency</param>
            /// <param name="outputFS">target sampling frequency</param>
            /// <param name="threadid">thread id if applicable</param>
            /// <param name="normalized">is this signal normalized? If so, we will not scale it to match the energy of the original.</param>
            /// <returns>resampled signal</returns>
            public static float[] Resample(float[] Input, int inputFS, int outputFS, int threadid, bool normalized)
            {
                double[] IN = new double[Input.Length];
                for(int i = 0; i <  Input.Length; i++) IN[i] = Input[i];
                Array.Resize(ref IN, Input.Length * 2 - 1);
                Complex[] Spec = Pach_SP.FFT_General(IN, threadid);
                Spec.Reverse();
                Array.Resize(ref Spec, (int)(((double)outputFS / (double)inputFS) * IN.Length / 2));
                Spec.Reverse();
                Spec = Pach_SP.Mirror_Spectrum(Spec);
                double[] s_out = Pach_SP.IFFT_Real_General(Spec, threadid);
                float[] f_out = new float[s_out.Length];
                double factor = normalized ? 1 : Math.Sqrt(s_out.Length) * Math.Sqrt(IN.Length);
                for (int i = 0; i < s_out.Length; i++)
                {
                    s_out[i] /= factor;
                    f_out[i] = (float) s_out[i];
                }
                return f_out;
            }

            /// <summary>
            /// Standard resampling algorithm...
            /// </summary>
            /// <param name="Input">input signal</param>
            /// <param name="inputFS">input sampling frequency</param>
            /// <param name="outputFS">target sampling frequency</param>
            /// <param name="threadid">thread id if applicable</param>
            /// <param name="normalized">is this signal normalized? If so, we will not scale it to match the energy of the original.</param>
            /// <returns>resampled signal</returns>
            public static double[] Resample(double[] Input, int inputFS, int outputFS, int threadid, bool normalized)
            {
                double[] IN = Input.Clone() as double[];
                Array.Resize(ref IN, Input.Length * 2 - 1);
                Complex[] Spec = Pach_SP.FFT_General(IN, threadid);
                Spec.Reverse();
                Array.Resize(ref Spec, (int)(((double)outputFS / (double)inputFS) * IN.Length / 2));
                Spec.Reverse();
                Spec = Pach_SP.Mirror_Spectrum(Spec);
                double[] s_out = Pach_SP.IFFT_Real_General(Spec, threadid);
                double factor = normalized ? 1 : Math.Sqrt(s_out.Length) * Math.Sqrt(IN.Length);
                for (int i = 0; i < s_out.Length; i++) s_out[i] /= factor;
                return s_out;
            }

            /// <summary>
            /// Resampling algorithm using cubic spline interpolation...
            /// </summary>
            /// <param name="Input">input signal</param>
            /// <param name="inputFS">input sampling frequency</param>
            /// <param name="outputFS">target sampling frequency</param>
            /// <param name="threadid">thread id if applicable</param>
            /// <param name="normalized">is this signal normalized? If so, we will not scale it to match the energy of the original.</param>
            /// <returns>resampled signal</returns>
            public static double[] Resample_Cubic(double[] Input, int inputFS, int outputFS, int threadid, bool normalized = false)
            {
                double[] Time = new double[Input.Length];
                double maxtime = (double)Input.Length / inputFS;
                int max_sample = (int)Math.Floor(outputFS * maxtime);
                for (int i = 0; i < Input.Length; i++) Time[i] = (double)i / inputFS;
                MathNet.Numerics.Interpolation.CubicSpline res = MathNet.Numerics.Interpolation.CubicSpline.InterpolateAkima(Time, Input);
                double Factor = normalized ? 1 : (double)outputFS / inputFS;
                double[] output = new double[max_sample];
                for (int i = 0; i < max_sample; i++)
                {
                    output[i] = res.Interpolate((double)i / outputFS) / Factor;
                }
                return output;
            }

            public static void ScaleRoot(ref Complex[] IN)
            {
                double factor = Math.Sqrt(IN.Length);
                for (int i = 0; i < IN.Length; i++) IN[i] /= factor;
            }

            public static void ScaleRoot(ref double[] IN)
            {
                double factor = Math.Sqrt(IN.Length);
                for (int i = 0; i < IN.Length; i++) IN[i] /= factor;
            }

            public static void Scale(ref Complex[] IN)
            {
                for (int i = 0; i < IN.Length; i++) IN[i] /= IN.Length;
            }

            public static void Scale(ref double[] IN)
            {
                for (int i = 0; i < IN.Length; i++) IN[i] /= IN.Length;
            }

            public static double[] Magnitude_Spectrum(double[] Octave_pressure, int sample_frequency, int length_starttofinish, int threadid)
            {
                if (Octave_pressure == null || (Octave_pressure.Length != 8 && Octave_pressure.Length != 24) || Octave_pressure.Any(v => v < 0 || double.IsNaN(v) || double.IsInfinity(v))) throw new ArgumentException("Eight or 24 finite, nonnegative band pressures are required.", nameof(Octave_pressure));
                if (sample_frequency <= 0) throw new ArgumentOutOfRangeException(nameof(sample_frequency));
                if (length_starttofinish < 2) throw new ArgumentOutOfRangeException(nameof(length_starttofinish));
                if (Octave_pressure.All(v => v == 0)) return new double[length_starttofinish / 2];
                int bandCount = Octave_pressure.Length;
                double[] centers = bandCount == 24 ? Utilities.AcousticalMath.ThirdOctaveCenters() : null;
                double edge = bandCount == 24 ? Math.Pow(2, 1.0 / 6) : Utilities.Numerics.rt2;
                double[] p_i = new double[length_starttofinish / 2];
                double df = (double)(sample_frequency) / (double)length_starttofinish;

                int oct = 0;
                ///////////////////////////////////////////////////////////////////
                ///Do the bottom frequencies
                double ctr = centers == null ? 62.5 * Math.Pow(2, oct) : centers[oct];
                double freq_l = ctr / edge;
                double freq_u = ctr * edge;
                int idl = 0;
                int idu = (int)Math.Round(freq_u / df);
                int ctr_id = ((idu + (int)Math.Round(freq_l / df)) / 2);
                double l = Math.Sqrt(idu - idl) * Math.Sqrt(2);
                int length;
                if (Octave_pressure[1] == 0)
                {
                    //do nothing. boundaries stay as they are...
                    length = idu;
                }
                else if (Octave_pressure[1] * .25 / Octave_pressure[0] > 0.002503912)
                {
                    ///Use default overflow...
                    //TODO: Default overflow needs work...
                    length = (int)(idu / (1 - 1d / 16));
                }
                else
                {
                    //calculate how much overflow can be tolerated...
                    double ph = RCos_Integral.Integrate(Octave_pressure[1] * .25 / Octave_pressure[0]);
                    //Idu is at ph. end of total bin is 0 to idu + ph.
                    length = (int)(idu / (1 - ph));
                }

                double[] magspec = new double[length];

                double mod = 0;

                int t_length = ctr_id - 0;
                for (int i = 0; i < t_length; i++)
                {
                    double v = 0;
                    v = (-Math.Cos(Math.PI * (double)i / t_length) + 1);
                    magspec[i] = v;
                    mod += magspec[i];
                }

                t_length = magspec.Length - ctr_id;
                for (int i = 0; i < t_length; i++)
                {
                    double v = (-Math.Cos(Math.PI + Math.PI * (double)i / t_length) + 1);
                    magspec[i + ctr_id] = v * v;
                    mod += magspec[i];
                }

                //TODO: handle step discontinuity resuling at high end of this bin.

                mod = Octave_pressure[oct] * Octave_pressure[oct] / (mod * 2);
                for (int i = 0; i < magspec.Length; i++)
                {
                    if ((idl + i) <= p_i.Length)
                        p_i[idl + i] += Math.Sqrt(magspec[i] * mod);
                }

                ///Do the top frequencies...
                oct = bandCount - 1;
                ctr = centers == null ? 62.5 * Math.Pow(2, oct) : centers[oct];
                freq_l = ctr / edge;
                freq_u = ctr * edge;
                idl = (int)Math.Round(freq_l / df);
                idu = (int)Math.Round(freq_u / df);
                ctr_id = (idu + idl) / 2;
                l = Math.Sqrt(idu - idl) * Math.Sqrt(2);
                length = (int)(length_starttofinish / 2) - idl;
                if (Octave_pressure[oct - 1] == 0)
                {
                    //do nothing. boundaries stay as they are...
                    length = (idu - idl);
                }
                else if (Octave_pressure[oct - 1] * .25 / Octave_pressure[oct] > 0.019572846)
                {
                    ///Use default overflow... 
                    /// TODO: Default Overflow is incorrect...
                    length = (int)((idu - idl) / (1 - 1d / 8)); //Check that this does not overload the neighboring bin...
                }
                else
                {
                    //calculate how much overflow  can be tolerated...
                    double ph = RCos_Integral.Integrate(Octave_pressure[oct - 1] * .25 / Octave_pressure[oct]);
                    //Idu is at ph. end of total bin is 0 to idu + ph.
                    int add = (int)((idu - idl) / (1 - ph)) - (idu - idl);
                    length += add;
                    idl -= add;
                }

                magspec = new double[length];

                mod = 0;
                t_length = ctr_id - idl;
                for (int i = 0; i < t_length; i++)
                {
                    double v = 0;
                    v = (-Math.Cos(Math.PI * (double)i / t_length) + 1);
                    magspec[i] = v * v;
                    mod += magspec[i];
                }

                t_length = idu - ctr_id;
                for (int i = 0; i < t_length; i++)
                {
                    double v = 0;
                    v = (-Math.Cos(Math.PI + Math.PI * (double)i / t_length) + 1);
                    magspec[i + ctr_id - idl] = v * v;
                    if (i < (idu - idl)) mod += magspec[i];
                }
                mod = Octave_pressure[oct] * Octave_pressure[oct] / (mod * 2);
                for (int i = 0; i < magspec.Length; i++)
                {
                    if ((idl + i) > p_i.Length) break;
                    p_i[idl + i] += Math.Sqrt(magspec[i] * mod);
                }

                //////////////////////////////////////////////////////////////////
                for (oct = 1; oct < bandCount - 1; oct++)
                {
                    if (Octave_pressure[oct] == 0) continue;

                    ctr = centers == null ? 62.5 * Math.Pow(2, oct) : centers[oct];
                    freq_l = ctr / edge;
                    freq_u = ctr * edge;
                    idl = (int)Math.Round(freq_l / df);
                    idu = (int)Math.Round(freq_u / df);
                    l = Math.Sqrt(idu - idl) * Math.Sqrt(2);
                    length = idu - idl;
                    ctr_id = (idu + idl) / 2;
                    double ph_l = 0;
                    double ph_u = 0;
                    if (Octave_pressure[oct + 1] == 0)
                    {
                        //do nothing. boundaries stay as they are...
                    }
                    else if (Octave_pressure[oct + 1] * .25 / Octave_pressure[oct] > 0.019572846) //The area under the curve at phase = pi/4
                    {
                        ///Use default overflow...
                        //length += ((idu - (int)(ctr / df)) / 2);
                        ph_u = 1d / 8;
                    }
                    else
                    {
                        //calculate how much overflow  can be tolerated...
                        double ph = RCos_Integral.Integrate(Octave_pressure[oct + 1] * .25 / Octave_pressure[oct]);
                        //Idu is at ph. end of total bin is 0 to idu + ph.
                        ph_u = ph;
                    }

                    if (Octave_pressure[oct - 1] == 0)
                    {
                        //do nothing. boundaries stay as they are...
                    }
                    else if (Octave_pressure[oct - 1] * .25 / Octave_pressure[oct] > 0.002503912)//The area under the curve at phase = pi/8
                    {
                        ///Use default overflow...
                        //length += ((idu - (int)(ctr / df)) / 2);
                        ph_l += 1d / 16;
                    }
                    else
                    {
                        //calculate how much overflow  can be tolerated...
                        double ph = RCos_Integral.Integrate(Octave_pressure[oct - 1] * .25 / Octave_pressure[oct]);
                        //Idu is at ph. end of total bin is 0 to idu + ph.
                        ph_l += ph;
                    }

                    length = (int)(length / (1 - ph_l - ph_u));
                    idl -= (int)(length * ph_l);
                    magspec = new double[length];

                    mod = 0;
                    t_length = ctr_id - idl;
                    for (int i = 0; i < t_length; i++)
                    {
                        double v = 0;
                        v = (-Math.Cos(Math.PI * (double)i / t_length) + 1);
                        magspec[i] = v * v;
                        mod += magspec[i];
                    }

                    t_length = idu - ctr_id;
                    for (int i = 0; i < t_length; i++)
                    {
                        double v = 0;
                        v = (-Math.Cos(Math.PI + Math.PI * (double)i / t_length) + 1);
                        magspec[i + ctr_id - idl] = v * v;
                        mod += magspec[i];
                    }

                    mod = Octave_pressure[oct] * Octave_pressure[oct] / (mod * 2);
                    for (int i = 0; i < magspec.Length; i++)
                    {
                        if ((idl + i) >= p_i.Length) break;
                        p_i[idl + i] += Math.Sqrt(magspec[i] * mod);
                    }
                }
                return p_i;
            }

            public static double[] Magnitude_Filter(double[] Octave_pressure, int sample_frequency, int length_starttofinish, int threadid)
            {
                int spec_length = length_starttofinish / 2;
                List<double> f = new List<double>();
                List<double> pr = new List<double>();

                if (Octave_pressure.Length == 8)
                {
                    f.Add(0);
                    for (int oct = 0; oct < 9; oct++)
                    {
                        double c = 62.5 * Math.Pow(2, oct);
                        f.Add(c / Utilities.Numerics.rt2);
                        f.Add(c * 0.8);
                        f.Add(c);
                        f.Add(c * 1.2);
                    }
                    f.Add(sample_frequency / 2.0);

                    pr.Add(Octave_pressure[0] * 1e-1);
                    pr.Add(Octave_pressure[0]);
                    pr.Add(Octave_pressure[0]);
                    pr.Add(Octave_pressure[0]);
                    pr.Add(Octave_pressure[0]);

                    for (int oct = 1; oct < 8; oct++)
                    {
                        double min = Math.Min(Octave_pressure[oct], pr.Last());
                        double max = Math.Max(Octave_pressure[oct], pr.Last());
                        pr.Add(max * .95 + min * .05);
                        pr.Add(Octave_pressure[oct]);
                        pr.Add(Octave_pressure[oct]);
                        pr.Add(Octave_pressure[oct]);
                    }
                    if (pr.Count < f.Count) pr.Add(Octave_pressure[7]);       // 8k
                    if (pr.Count < f.Count) pr.Add(Octave_pressure[7]);       // 8k
                    if (pr.Count < f.Count) pr.Add(Octave_pressure[7] * .9);  // 10k
                    if (pr.Count < f.Count) pr.Add(Octave_pressure[7] * .5);  // 12k
                    if (pr.Count < f.Count) pr.Add(Octave_pressure[7] * .25); // 16k
                    int mod = 0;
                    while (pr.Count < f.Count)
                    {
                        mod++;
                        pr.Add(Octave_pressure[7] * .125 * Math.Pow(.5, mod));
                    }
                }
                else if (Octave_pressure.Length == 24)
                {
                    f.Add(20);
                    pr.Add(Octave_pressure[0] * 0.0001);
                    for (int oct = 0; oct < 24; oct++)
                    {
                        f.Add(Utilities.AcousticalMath.ThirdOctaveCenters()[oct]);
                        pr.Add(Octave_pressure[oct]);
                    }
                    f.Add(sample_frequency / 2.0);
                    pr.Add(Octave_pressure[23] * 0.0001);
                }
                else throw new Exception();

                var prm = MathNet.Numerics.Interpolation.CubicSpline.InterpolateAkimaSorted(f.ToArray(), pr.ToArray());

                double[] p_i = new double[spec_length];

                // IMPORTANT: sample 0..Nyquist. j=0=>DC, j=spec_length-1=>Nyquist
                double step = (sample_frequency / 2.0) / (spec_length - 1);
                for (int j = 0; j < spec_length; j++)
                {
                    double fr = j * step;
                    double val = prm.Interpolate(fr);
                    p_i[j] = val < 0 ? 0 : val;
                }
                p_i[0] = 0; // ensure no DC

                // Per-octave energy balancing (iterative normalization)
                //int bandCount = Octave_pressure.Length;
                //double[] idxL = new double[bandCount];
                //double[] idxU = new double[bandCount];

                //for (int oct = 0; oct < bandCount; oct++)
                //{
                //    double ctr = (Octave_pressure.Length == 8) ? 62.5 * Math.Pow(2, oct) : 20 * Math.Pow(2, oct / 3.0 + 1);
                //    double fl = ctr / Utilities.Numerics.rt2;
                //    double fu = ctr * Utilities.Numerics.rt2;

                //    int kL = Math.Max(0, (int)Math.Round(fl / step));
                //    int kU = Math.Min(spec_length - 1, (int)Math.Round(fu / step));
                //    idxL[oct] = kL;
                //    idxU[oct] = kU;
                //}

                //int iters = 4;           // few passes are enough
                //double relax = 0.6;      // relaxation to avoid ping-pong on overlaps
                //for (int it = 0; it < iters; it++)
                //{
                //    for (int oct = 0; oct < bandCount; oct++)
                //    {
                //        int kL = (int)idxL[oct];
                //        int kU = (int)idxU[oct];
                //        if (kU <= kL) continue;

                //        // current “energy” in this band (proportional to time-domain energy by Parseval)
                //        double E = 0;
                //        for (int k = kL; k <= kU; k++) E += p_i[k] * p_i[k];

                //        double Etarget = Octave_pressure[oct] * Octave_pressure[oct];
                //        if (E <= 0 || Etarget <= 0) continue;

                //        double g = Math.Sqrt(Etarget / E);
                //        double s = 1.0 + (g - 1.0) * relax;

                //        for (int k = kL; k <= kU; k++) p_i[k] *= s;
                //    }
                //}

                return p_i;
            }

            public static double[] Magnitude_Filter_BW(double[] Octave_pressure, int sample_frequency, int length_starttofinish, int threadid)
            {
                //double rt2 = Math.Sqrt(2);
                int spec_length = length_starttofinish / 2;

                //List<double> f = new List<double>();
                //List<double> fl = new List<double>();
                //List<double> fu = new List<double>();
                //f.Add(0);
                //f.Add(31.25 * rt2);

                //for (int oct = 0; oct < 9; oct++)
                //{
                //    f.Add(62.5 * Math.Pow(2, oct));
                //    f.Add(rt2 * 62.5 * Math.Pow(2, oct));
                //}
                //f.Add(sample_frequency / 2);

                double[] output = new double[spec_length];
                double[] samplep = new double[spec_length];
                double fs_l = sample_frequency / spec_length;

                for (int oct = 0; oct < Octave_pressure.Length; oct++)
                {
                    double f = Octave_pressure.Length == 24 ? Utilities.AcousticalMath.ThirdOctaveCenters()[oct] : 62.5 * Math.Pow(2, oct);
                    double edge = Octave_pressure.Length == 24 ? Math.Pow(2, 1.0 / 6) : Utilities.Numerics.rt2;
                    double fl = (Octave_pressure.Length == 24 ? 1.0 : 1.1) * f / edge;
                    double fu = (Octave_pressure.Length == 24 ? 1.0 : .9) * f * edge;
                    samplep = Audio.Pach_SP.IIR_Design.Butter_FreqResponse(10, fl, fu, sample_frequency, spec_length);
                    //double m = samplep.Max();
                    for (int i = 0; i < spec_length; i++)
                    {
                        //double w_f = i * fs_l;
                        //output[i] = Octave_pressure[oct] * 1025 / (Math.Sqrt(1 + Math.Pow(w_f / fl, 20)) * Math.Sqrt(1 + Math.Pow(fu / w_f, 20)));
                        output[i] = Math.Max(Octave_pressure[oct] * samplep[i], output[i]);///m;
                    }
                }

                return output;

                //List<double> pr = new List<double>();
                //pr.Add(Octave_pressure[0]);
                //pr.Add(Octave_pressure[0]);

                //for (int oct = 0; oct < 7; oct++)
                //{
                //    pr.Add(Octave_pressure[oct]);
                //    pr.Add((Octave_pressure[oct] + Octave_pressure[oct + 1]) / 2);
                //}
                //if (pr.Count < f.Count) pr.Add(Octave_pressure[7]);//8k
                //if (pr.Count < f.Count) pr.Add(Octave_pressure[7]*.5);//10k
                //if (pr.Count < f.Count) pr.Add(Octave_pressure[7]*.25);//12k
                //if (pr.Count < f.Count) pr.Add(Octave_pressure[7]*.125);//16k
                //int mod = 0;
                //while (pr.Count < f.Count)
                //{
                //    mod++;
                //    pr.Add(Octave_pressure[7] * .125 * Math.Pow(.5,mod));
                //}

                //MathNet.Numerics.Interpolation.CubicSpline prm = MathNet.Numerics.Interpolation.CubicSpline.InterpolateAkimaSorted(f.ToArray(), pr.ToArray());

                //double[] p_i = new double[spec_length];

                //for (int j = 0; j < spec_length; j++)
                //{
                //    double fr = (j + 1) * (sample_frequency / 2) / spec_length;
                //    p_i[j] = prm.Interpolate(fr);// / (fr);
                //    if (p_i[j] < 0) p_i[j] = 0;
                //}

                //return p_i;
            }

            public static System.Numerics.Complex[] Minimum_Phase_Spectrum(double[] Octave_pressure, int sample_frequency, int length_starttofinish, int threadid)
            {
                double[] M_spec = Magnitude_Spectrum(Octave_pressure, sample_frequency, length_starttofinish, threadid);
                if (M_spec.Any(v => v < 0 || double.IsNaN(v) || double.IsInfinity(v))) throw new ArithmeticException("Magnitude spectrum is not finite and nonnegative.");
                if (M_spec.All(v => v == 0)) return new Complex[length_starttofinish / 2];

                System.Numerics.Complex[] logspec = new System.Numerics.Complex[M_spec.Length];
                for (int i = 0; i < M_spec.Length; i++)
                {
                    if (M_spec[i] == 0) logspec[i] = -100;
                    else logspec[i] = Math.Log(M_spec[i]);
                }

                double[] real_cepstrum = IFFT_Real_General(Mirror_Spectrum(logspec), threadid);
                Scale(ref real_cepstrum);

                double[] ym = new double[length_starttofinish / 2];
                ym[0] = real_cepstrum[0];

                for (int i = 1; i < length_starttofinish / 4; i++)
                {
                    ym[i] = 2 * real_cepstrum[i];
                }
                ym[length_starttofinish / 4] = real_cepstrum[length_starttofinish / 4];
                System.Numerics.Complex[] ymspec = FFT_General(ym, threadid);

                for (int i = 0; i < ymspec.Length; i++)
                {
                    ymspec[i] = Complex.Exp(ymspec[i]);
                }

                return ymspec;
            }

            public static double[] Minimum_Phase_Response(double[] M_spec, int sample_frequency, int threadid)
            {
                if (M_spec == null || M_spec.Length != 8192 || M_spec.Any(v => v < 0 || double.IsNaN(v) || double.IsInfinity(v))) throw new ArgumentException("8192 finite, nonnegative magnitudes are required.", nameof(M_spec));
                if (M_spec.All(v => v == 0)) return new double[16384];
                System.Numerics.Complex[] logspec = new System.Numerics.Complex[M_spec.Length];
                for (int i = 0; i < M_spec.Length; i++)
                {
                    if (M_spec[i] == 0) logspec[i] = -100;
                    else logspec[i] = Math.Log(M_spec[i]);
                }

                double[] real_cepstrum = IFFT_Real16384(Mirror_Spectrum(logspec), threadid);
                Scale(ref real_cepstrum);

                double[] ym = new double[real_cepstrum.Length];
                ym[0] = real_cepstrum[0];

                for (int i = 1; i < M_spec.Length; i++)
                {
                    ym[i] = 2 * real_cepstrum[i];
                }
                ym[M_spec.Length] = real_cepstrum[M_spec.Length];
                System.Numerics.Complex[] ymspec = FFT16384(ym, threadid);

                for (int i = 0; i < ymspec.Length; i++)
                {
                    ymspec[i] = Complex.Exp(ymspec[i]);
                }

                double[] Signal = IFFT_Real16384(ymspec, threadid);
                Scale(ref Signal);

                // The backward transform already places the causal response at sample zero.
                return Signal;
            }

            public static double[] Minimum_Phase_Signal(double[] Octave_pressure, int sample_frequency, int length_starttofinish, int threadid)
            {
                double[] M_spec = Magnitude_Spectrum(Octave_pressure, sample_frequency, length_starttofinish, threadid);
                if (M_spec.Any(v => v < 0 || double.IsNaN(v) || double.IsInfinity(v))) throw new ArithmeticException("Magnitude spectrum is not finite and nonnegative.");
                if (M_spec.All(v => v == 0)) return new double[length_starttofinish];

                double sum_start = 0;
                for (int i = 0; i < M_spec.Length; i++) sum_start += M_spec[i] * M_spec[i];
                // Third-octave synthesis targets both spectral halves; retain the legacy octave calibration.
                if (Octave_pressure.Length == 24)
                    sum_start = 2 * sum_start - M_spec[0] * M_spec[0] + M_spec[M_spec.Length - 1] * M_spec[M_spec.Length - 1];

                System.Numerics.Complex[] logspec = new System.Numerics.Complex[M_spec.Length];

                double min = double.MaxValue;

                for (int i = 0; i < M_spec.Length; i++)
                {
                    if (M_spec[i] != 0) min = Math.Min(M_spec[i], min);
                }

                for (int i = 0; i < M_spec.Length; i++)
                {
                    if (M_spec[i] == 0) logspec[i] = Math.Log(min * 0.01);
                    else logspec[i] = Math.Log(M_spec[i]);
                }

                double[] real_cepstrum = IFFT_Real_General(Mirror_Spectrum(logspec), threadid);
                Scale(ref real_cepstrum);

                double[] ym = new double[length_starttofinish];
                ym[0] = real_cepstrum[0];

                for (int i = 1; i < length_starttofinish / 2; i++)
                {
                    ym[i] = 2 * real_cepstrum[i];
                }
                ym[length_starttofinish / 2] = real_cepstrum[length_starttofinish / 2];
                System.Numerics.Complex[] ymspec = FFT_General(ym, threadid);

                for (int i = 0; i < ymspec.Length; i++)
                {
                    ymspec[i] = Complex.Exp(ymspec[i]);
                }

                double[] Signal = IFFT_Real_General(ymspec, threadid);
                //Scale(ref Signal);
                double[] S2 = new double[Signal.Length];
                double signalEnergy = Signal.Select(s => s * s).Sum();
                if (!(signalEnergy > 0) || double.IsInfinity(signalEnergy) || double.IsNaN(sum_start) || double.IsInfinity(sum_start)) throw new ArithmeticException("Minimum-phase energy cannot be normalized.");
                double scaleFactor = Math.Sqrt(sum_start / signalEnergy);
                if (double.IsInfinity(scaleFactor)) throw new ArithmeticException("Minimum-phase normalization overflowed.");
                for (int i = 0; i < Signal.Length; i++) S2[i] = Signal[i] * scaleFactor;

                return S2;
            }

            public static double[] Minimum_Phase_Complex(Complex[] H, int threadId)
            {
                if (H == null || H.Length == 0 || H.Any(v => double.IsNaN(v.Magnitude) || double.IsInfinity(v.Magnitude))) throw new ArgumentException("A finite, nonempty spectrum is required.", nameof(H));
                if (H.All(v => v == Complex.Zero)) return new double[H.Length];
                int N = H.Length;

                double sum_start = 0;
                for (int i = 0; i < N; i++)
                    sum_start += H[i].Magnitude * H[i].Magnitude;

                double min = double.MaxValue;
                for (int i = 0; i < N; i++)
                    if (H[i].Magnitude != 0) min = Math.Min(H[i].Magnitude, min);

                Complex[] logspec = new Complex[N];
                for (int i = 0; i < N; i++)
                {
                    double mag = H[i].Magnitude == 0 ? min * 0.01 : H[i].Magnitude;
                    logspec[i] = new Complex(Math.Log(mag), 0);
                }

                double[] real_cepstrum = IFFT_Real_General(Mirror_Spectrum(logspec), threadId);
                Scale(ref real_cepstrum);

                double[] ym = new double[N];
                ym[0] = real_cepstrum[0];
                int half = N / 2;
                for (int i = 1; i < half; i++)
                    ym[i] = 2 * real_cepstrum[i];
                if (N % 2 == 0) ym[half] = real_cepstrum[half];

                Complex[] ymspec = FFT_General(ym, threadId);
                for (int i = 0; i < ymspec.Length; i++)
                    ymspec[i] = Complex.Exp(ymspec[i]);

                double[] Signal = IFFT_Real_General(ymspec, threadId);

                double signalEnergy = Signal.Select(s => s * s).Sum();
                if (!(signalEnergy > 0) || double.IsInfinity(signalEnergy) || double.IsNaN(sum_start) || double.IsInfinity(sum_start)) throw new ArithmeticException("Minimum-phase energy cannot be normalized.");
                double scaleFactor = Math.Sqrt(sum_start / signalEnergy);
                if (double.IsInfinity(scaleFactor)) throw new ArithmeticException("Minimum-phase normalization overflowed.");
                for (int i = 0; i < Signal.Length; i++)
                    Signal[i] *= scaleFactor;

                return Signal;
            }

            public static double[] Linear_Phase_Signal(double[] Octave_pressure, int sample_frequency, int length_starttofinish, int threadid)
            {
                double[] M_s = Magnitude_Spectrum(Octave_pressure, sample_frequency, length_starttofinish, threadid);
                Complex[] M_spec = new Complex[M_s.Length];

                for (int i = 0; i < M_s.Length; i++)
                {
                    M_spec[i] = M_s[i];
                }

                ///////////////Create Zero Phase Time Domain Filter/////////////
                double[] prefilter = IFFT_Real_General(Mirror_Spectrum(M_spec), threadid);
                double scale = Math.Pow(prefilter.Length, 2.0);
                //Rotate filter in time domain to center.
                int hw = prefilter.Length / 2;
                double[] filter = new double[prefilter.Length];

                for (int i = 0; i < prefilter.Length; i++)
                {
                    filter[i] = prefilter[i] / scale;
                }

                return filter;
            }

            public static double[] Linear_Phase_Signal_Centered(double[] Octave_pressure, int sample_frequency, int length_starttofinish, int threadid)
            {
                double[] M_s = Magnitude_Spectrum(Octave_pressure, sample_frequency, length_starttofinish, threadid);
                Complex[] M_spec = new Complex[M_s.Length];

                for (int i = 0; i < M_s.Length; i++)
                {
                    M_spec[i] = M_s[i];
                }

                ///////////////Create Zero Phase Time Domain Filter/////////////
                double[] prefilter = IFFT_Real_General(Mirror_Spectrum(M_spec), threadid);
                double scale = Math.Pow(prefilter.Length, 2.0);
                //Rotate filter in time domain to center.
                int hw = prefilter.Length / 2;
                double[] filter = new double[prefilter.Length];

                for (int i = 0; i < prefilter.Length; i++)
                {
                    filter[i] = prefilter[(i + hw) % prefilter.Length] / scale;
                }

                return filter;
            }

            public static Complex[] Linear_Phase_Spectrum(double[] Octave_pressure, int sample_frequency, int length_starttofinish, int threadid)
            {
                double[] M_s = Magnitude_Spectrum(Octave_pressure, sample_frequency, length_starttofinish, threadid);
                Complex[] M_spec = new Complex[M_s.Length];

                for (int i = 0; i < M_s.Length; i++)
                {
                    M_spec[i] = M_s[i];
                }

                ///////////////Create Zero Phase Time Domain Filter/////////////
                double[] prefilter = IFFT_Real16384(Mirror_Spectrum(M_spec), threadid);
                double scale = 2 * Math.Pow(prefilter.Length, 3.0 / 2.0);
                //Rotate filter in time domain to center.
                int hw = prefilter.Length / 2;
                double[] filter = new double[prefilter.Length];

                for (int i = 0; i < prefilter.Length; i++)
                {
                    filter[i] = prefilter[(i + hw) % prefilter.Length] / scale;
                }

                Complex[] spectrum = FFT16384(filter, threadid);
                Array.Resize<Complex>(ref spectrum, hw);
                return spectrum;
            }

            public static double[] Linear_Phase_Response(double[] M_spec, int sample_frequency, int threadid)
            {
                ///////////////Create Zero Phase Time Domain Filter/////////////
                double[] prefilter = IFFT_Real16384(Mirror_Spectrum(M_spec), threadid);
                double scale = 2 * Math.Pow(prefilter.Length, 2.0);
                //Rotate filter in time domain to center.
                int hw = prefilter.Length / 2;
                double[] filter = new double[prefilter.Length];
                //double[] SPL = new double[prefilter.Length];

                for (int i = 0; i < prefilter.Length; i++)
                {
                    filter[i] = prefilter[(i + hw) % prefilter.Length] / scale;
                    //SPL[i] = 10 * Math.Log10(Math.Pow(filter[i] / 20E-6, 2));
                    //if (double.IsInfinity(SPL[i])) SPL[i] = -170;
                }

                return filter;
            }

            public static double[] Arbitrary_Phase_Response(System.Numerics.Complex[] M_spec, int sample_frequency, int threadid)
            {
                ///////////////Create Zero Phase Time Domain Filter/////////////
                double[] prefilter = (M_spec.Length == 8192) ? IFFT_Real16384(Mirror_Spectrum(M_spec), threadid) : IFFT_Real_General(Mirror_Spectrum(M_spec), threadid);
                double scale = 2 * Math.Pow(prefilter.Length, 2.0);
                //Rotate filter in time domain to center.
                int hw = prefilter.Length / 2;
                double[] filter = new double[prefilter.Length];

                for (int i = 0; i < prefilter.Length; i++)
                {
                    filter[i] = prefilter[(i + hw) % prefilter.Length] / scale;
                }

                return filter;
            }

            /// <summary>
            /// Reconstruct IR by convolving each octave-band echogram (pressure RMS envelope at 44.1 kHz)
            /// with a deterministic band-limited carrier (noise inside that octave). No Transfer_Function,
            /// no per-slice synthesis. Carriers have RMS=1 so envelope scaling maps directly to pressure.
            /// </summary>
            /// <param name="Octave_PRMS">[8 or 24][T] per-band pressure echograms</param>
            /// <param name="SWL">Source weighting matching the pressure band count</param>
            /// <param name="sample_frequency">Input pressure-histogram sampling frequency</param>
            /// <param name="sample_frequency_out">Output waveform sampling frequency</param>
            /// <param name="reuseEdgeForOutside">If true, below 63 Hz and above 8 kHz energy just follows band 0 / 7 carriers</param>
            public static double[] ETCToFilter(double[][] Octave_PRMS, double[] SWL, int sample_frequency = 44100, int sample_frequency_out = 44100, bool reuseEdgeForOutside = true)
            {
                return ETCToFilter(Octave_PRMS, SWL, sample_frequency, sample_frequency_out, reuseEdgeForOutside, null, -1);
            }

            internal static double[] ETCToFilter(double[][] Octave_PRMS, double[] SWL, int sample_frequency, int sample_frequency_out, bool reuseEdgeForOutside, Coherent_Source_Waveforms sourceWaveforms, int sourceIndex, int selectedBand = -1, double[] steeringDelays = null, double filterTime = 0)
            {
                if (sample_frequency <= 0 || sample_frequency_out <= 0) throw new ArgumentOutOfRangeException("Sample frequencies must be positive.");
                if (Octave_PRMS == null || (Octave_PRMS.Length != 8 && Octave_PRMS.Length != 24))
                    throw new ArgumentException("Pressure histograms must contain 8 or 24 bands.");
                int bands = Octave_PRMS.Length;
                if (SWL == null || SWL.Length != bands) throw new ArgumentException("Source spectrum and histogram band counts differ.");
                if (Octave_PRMS[0] == null) throw new ArgumentException("Pressure bands must not be null.");
                int T = Octave_PRMS[0].Length;
                for (int b = 1; b < bands; b++)
                    if (Octave_PRMS[b] == null || Octave_PRMS[b].Length != T) throw new ArgumentException("Inconsistent band lengths.");

                if (sample_frequency != sample_frequency_out)
                {
                    double ratio = (double)sample_frequency_out / sample_frequency;
                    int outputSamples = (int)Math.Ceiling(T * ratio);
                    double[][] resampled = new double[bands][];
                    for (int band = 0; band < bands; band++)
                    {
                        resampled[band] = new double[outputSamples];
                        for (int time = 0; time < T; time++)
                            resampled[band][Math.Min(outputSamples - 1, (int)Math.Round(time * ratio))] += Octave_PRMS[band][time];
                    }
                    return ETCToFilter(resampled, SWL, sample_frequency_out, sample_frequency_out, reuseEdgeForOutside, sourceWaveforms, sourceIndex, selectedBand, steeringDelays, filterTime);
                }
                int carrierLength = 16384;

                double[] p_mod = new double[bands];
                for (int i = 0; i < bands; i++) p_mod[i] = Math.Pow(10, (120 - SWL[i]) / 20.0);

                // Precompute carriers
                double[][] carriers = new double[bands][];
                for (int b = 0; b < bands; b++)
                {
                    if (sourceWaveforms != null)
                    {
                        if (selectedBand >= 0 && selectedBand != b) continue;
                        double[] pressure = new double[bands]; pressure[b] = 1;
                        double minimum = steeringDelays == null ? 0 : steeringDelays.Min();
                        double[] delays = steeringDelays == null ? new double[] { 0 } : steeringDelays.Select(delay => delay - minimum).ToArray();
                        double fraction = Math.Max(0, filterTime - Math.Floor(filterTime * sample_frequency) / sample_frequency);
                        carriers[b] = sourceWaveforms.Response(sourceIndex, pressure, b, delays, fraction, sample_frequency, 0);
                        carrierLength = Math.Max(carrierLength, carriers[b].Length);
                        continue;
                    }
                    double fc = bands == 24 ? Utilities.AcousticalMath.ThirdOctaveCenters()[b] : 62.5 * Math.Pow(2, b);
                    double edge = bands == 24 ? Math.Pow(2, 1.0 / 6) : Utilities.Numerics.rt2;
                    double fl = fc / edge;
                    double fu = bands == 24 ? Math.Min(fc * edge, sample_frequency * .5) : fc * edge;
                    if (fl >= fu) { carriers[b] = new double[carrierLength]; continue; }
                    carriers[b] = GenerateBandLimitedSincPulse(carrierLength, sample_frequency, fl, fu);
                }

                // Output length = T + carrierLength - 1
                int outLen = T + carrierLength - 1;
                double[] IR = new double[outLen];

                double Inv_N = 1.0;// carrierLength;//Octave_PRMS[0].Length;

                // Convolve each band envelope with its carrier (FFT convolution)
                for (int b = 0; b < bands; b++)
                {
                    if (carriers[b] == null) continue;
                    double[] env = new double[T];
                    double scale = p_mod[b];
                    var src = Octave_PRMS[b];
                    for (int t = 0; t < T; t++)
                        env[t] = src[t] * scale;

                    double[] bandIR = FFT_Convolution_double(env, carriers[b], 0);
                    int copyLen = Math.Min(outLen, bandIR.Length);
                    for (int i = 0; i < copyLen; i++)
                        IR[i] += bandIR[i] * Inv_N;
                }

                // Preserve legacy octave-only extension; third-octave output uses its measured spectrum.
                if (bands == 8 && sourceWaveforms == null)
                {
                    // Calculate air attenuation coefficients for 8 kHz and 16 kHz using ISO 9613-1
                    double tempK = 20 + 273.15; // Convert to Kelvin
                    double pressurekPa = 101.325; // ISO9613_1_attencoef expects kPa
                    double humidity = 50.0; // Relative humidity in %

                    double atten8kHz = Pachyderm_Acoustic.Environment.Medium_Properties.ISO9613_1_attencoef(8000.0, tempK, pressurekPa, humidity);
                    double atten16kHz = Pachyderm_Acoustic.Environment.Medium_Properties.ISO9613_1_attencoef(16000.0, tempK, pressurekPa, humidity);

                    // Calculate additional attenuation per meter for 16 kHz relative to 8 kHz
                    double additionalAttenuation = atten16kHz - atten8kHz; // dB/m

                    // Create 16 kHz band carrier
                    double fc16k = 16000.0;
                    double fl16k = fc16k / Utilities.Numerics.rt2;
                    double fu16k = fc16k * Utilities.Numerics.rt2;
                    double[] carrier16k = GenerateBandLimitedSincPulse(carrierLength, sample_frequency, fl16k, fu16k);

                    // Create 16 kHz envelope from 8 kHz band with distance-dependent air attenuation
                    double[] env16k = new double[T];
                    double scale16k = p_mod[7]; // Use same SWL as 8 kHz band
                    double soundSpeed = 343.0; // m/s at 20°C
                    double samplePeriod = 1.0 / sample_frequency; // seconds

                    var src8k = Octave_PRMS[7]; // 8 kHz band
                    for (int t = 0; t < T; t++)
                    {
                        // Estimate distance based on time (rough approximation)
                        double estimatedDistance = t * samplePeriod * soundSpeed; // meters

                        // Apply additional air attenuation: Convert dB to linear scale
                        // Attenuation = 10^(-dB/20) for pressure
                        double attenuationFactor = Math.Pow(10, -additionalAttenuation * estimatedDistance / 20.0);

                        // Apply additional attenuation to 8 kHz data to get 16 kHz data
                        env16k[t] = src8k[t] * scale16k * attenuationFactor;
                    }

                    // Convolve 16 kHz envelope with its carrier
                    double[] bandIR16k = FFT_Convolution_double(env16k, carrier16k, 0);

                    // Add 16 kHz contribution to the IR
                    int copyLen16k = Math.Min(outLen, bandIR16k.Length);
                    for (int i = 0; i < copyLen16k; i++)
                        IR[i] += bandIR16k[i] * Inv_N;
                }

                return IR;
            }

            static double[] GenerateBandLimitedSincPulse(int length, int fs, double fl, double fu)
            {
                double[] carrier = new double[length];
                double fc = (fl + fu) / 2.0;
                double bw = fu - fl;
                double t0 = (length - 1) / 2.0;
                double norm = 0;

                for (int n = 0; n < length; n++)
                {
                    double t = (n - t0) / fs;
                    double sinc = (bw == 0) ? 1.0 : Math.Sin(Math.PI * bw * t) / (Math.PI * bw * t);
                    carrier[n] = sinc * Math.Cos(2 * Math.PI * fc * t);
                    //L1 Normalization:
                    norm += Math.Abs(carrier[n]);
                }

                norm = 2 / (norm * length);
                if (norm > 0)
                    for (int n = 0; n < length; n++) carrier[n] *= norm;

                return carrier;
            }

            /// <summary>
            /// Generate a deterministic real band-limited carrier (random phase noise confined to [fl,fu]),
            /// RMS-normalized to 1. Uses hard rectangular passband; can be softened later if desired.
            /// </summary>
            public static double[] ETCToFilter_Pulses(double[][] Octave_PRMS, double[] SWL, int sample_frequency_in = 44100, int sample_frequency_out = 44100)
            {
                if (Octave_PRMS == null || (Octave_PRMS.Length != 8 && Octave_PRMS.Length != 24) || Octave_PRMS[0] == null || Octave_PRMS.Any(b => b == null || b.Length != Octave_PRMS[0].Length)) throw new ArgumentException("Eight or 24 equal-length spectral bands are required.", nameof(Octave_PRMS));
                if (SWL == null || SWL.Length != Octave_PRMS.Length) throw new ArgumentException("Source levels must match the histogram band count.", nameof(SWL));
                if (sample_frequency_in <= 0 || sample_frequency_out <= 0) throw new ArgumentOutOfRangeException("Sample frequencies must be positive.");
                int length = 16384;
                double BW = (double)sample_frequency_out / (double)sample_frequency_in;
                double[] IR = new double[(int)Math.Floor((double)(Octave_PRMS[0].Length * BW)) + (int)length];

                double[] p_mod = new double[Octave_PRMS.Length];
                for (int i = 0; i < Octave_PRMS.Length; i++) p_mod[i] = Math.Pow(10, (120 - SWL[i]) / 20);

                int proc = Math.Min(System.Environment.ProcessorCount, Octave_PRMS[0].Length);
                double[][] partialIR = new double[proc][];
                int[] offsets = new int[proc];
                Parallel.For(0, proc, p =>
                {
                    int start = (int)((long)p * Octave_PRMS[0].Length / proc);
                    int end = (int)((long)(p + 1) * Octave_PRMS[0].Length / proc);
                    offsets[p] = (int)Math.Floor(start * BW);
                    double[] localIR = new double[(int)Math.Floor((end - 1) * BW) + length - offsets[p]];
                    double[] pulse;
                    for (int t = start; t < end; t++)
                    {
                        // build per-time-slice octave pressures (pressure RMS)
                        double[] pr = new double[Octave_PRMS.Length];
                        double sum = 0;
                        for (int oct = 0; oct < Octave_PRMS.Length; oct++)
                        {
                            pr[oct] = Math.Abs(Octave_PRMS[oct][t]) * p_mod[oct];
                            sum += pr[oct];
                        }
                        if (sum <= 0) continue;

                        // Synthesize the broadband pulse (min- or linear-phase as you already do)
                        pulse = Filter.Transfer_Function(pr, sample_frequency_out, length, p);

                        // Enforce per-band energy on this pulse using the exact pr targets (no diffuse assumption)
                        FitPulseBandEnergyHard(ref pulse, sample_frequency_out, pr, p);

                        // Place with fractional delay
                        double pos = t * BW;
                        int i0 = (int)Math.Floor(pos);

                        //// Add to IR
                        int maxCopy = Math.Min(pulse.Length, IR.Length - i0);
                        int requiredLength = i0 - offsets[p] + maxCopy;
                        if (requiredLength > localIR.Length) Array.Resize(ref localIR, requiredLength);
                        for (int k = 0; k < maxCopy; k++) localIR[i0 - offsets[p] + k] += pulse[k];
                    }
                    partialIR[p] = localIR;
                });

                for (int p = 0; p < proc; p++)
                    for (int i = 0; i < partialIR[p].Length; i++) IR[offsets[p] + i] += partialIR[p][i];

                return IR;
            }

            // Cache smooth octave masks per (specLen, fs) to avoid rebuilding every pulse
            static readonly System.Collections.Concurrent.ConcurrentDictionary<(int SpecLen, int Fs), double[][]> _octaveMaskCache = new();
            static void FitPulseBandEnergyHard(ref double[] pulse, int fs, double[] octavePressure, int threadId)
            {
                if (pulse == null || pulse.Length == 0) return;
                if (octavePressure == null || octavePressure.Length < 8) return;

                // FFT (full complex), bin layout: 0..N-1, with 0..half mirror
                var S = FFT_General(pulse, threadId);
                int N = S.Length;
                int half = N / 2;
                double ny = fs / 2.0;
                double df = (half > 0) ? ny / half : ny; // k in [0..half] -> f = k*df

                // ISO octave centers and bounds
                double[] fc = new double[octavePressure.Length];
                double[] fl = new double[octavePressure.Length];
                double[] fu = new double[octavePressure.Length];
                for (int b = 0; b < octavePressure.Length; b++)
                {
                    fc[b] = octavePressure.Length == 24 ? Utilities.AcousticalMath.ThirdOctaveCenters()[b] : 62.5 * Math.Pow(2, b);
                    fl[b] = fc[b] / (octavePressure.Length == 24 ? Math.Pow(2, 1.0 / 6) : Utilities.Numerics.rt2);
                    fu[b] = fc[b] * (octavePressure.Length == 24 ? Math.Pow(2, 1.0 / 6) : Utilities.Numerics.rt2);
                }

                // Winner-takes-all ownership using ISO bounds only (no IIRs)
                // If multiple bands cover a bin, pick the one with smallest |log2(f/fc)|.
                // If no band covers (below first or above last), mark unowned (-1) and optionally zero later.
                int[] owner = new int[half + 1];
                for (int k = 0; k <= half; k++)
                {
                    double f = k * df;
                    if (f <= 0) { owner[k] = -1; continue; }

                    int bestBand = -1;
                    double bestDist = double.MaxValue;
                    for (int b = 0; b < octavePressure.Length; b++)
                    {
                        if (f < fl[b] || f > fu[b]) continue;
                        double d = Math.Abs(Math.Log(f / fc[b]) / Math.Log(2.0)); // |log2(f/fc)|
                        if (d < bestDist) { bestDist = d; bestBand = b; }
                    }
                    owner[k] = bestBand; // may be -1 (unowned)
                }

                // Targets (pressure^2)
                double[] Et = new double[octavePressure.Length];
                for (int b = 0; b < octavePressure.Length; b++) Et[b] = octavePressure[b] * octavePressure[b];

                // Measure current per-band energy from owned bins (Parseval)
                double[] Em = new double[octavePressure.Length];

                // DC (only if owned; typically not, since fl0 > 0)
                if (owner[0] >= 0)
                {
                    int b0 = owner[0];
                    double m0 = S[0].Magnitude;
                    Em[b0] += m0 * m0;
                }

                // 1..half-1
                for (int k = 1; k < half; k++)
                {
                    int b = owner[k];
                    if (b < 0) continue;
                    double mag2 = S[k].Magnitude * S[k].Magnitude;
                    Em[b] += 2.0 * mag2; // conjugate pair
                }

                // Nyquist (even N)
                if (N % 2 == 0 && owner[half] >= 0)
                {
                    int bh = owner[half];
                    double mh = S[half].Magnitude;
                    Em[bh] += mh * mh;
                }

                for (int b = 0; b < octavePressure.Length; b++) Em[b] /= N; // time-domain energy

                // Per-band gains with safety clamps
                const double maxBoostDb = 24.0;  // +24 dB
                const double maxCutDb = -80.0; // -80 dB (zero-ish)
                double sMax = Math.Pow(10.0, maxBoostDb / 20.0);
                double sMin = Math.Pow(10.0, maxCutDb / 20.0);
                double epsE = 1e-24;

                double[] sb = new double[octavePressure.Length];
                for (int b = 0; b < octavePressure.Length; b++)
                {
                    if (Et[b] <= 0) { sb[b] = 0.0; continue; } // true zero band
                    double Emb = Math.Max(Em[b], epsE);
                    double s = Math.Sqrt(Et[b] / Emb);
                    if (double.IsNaN(s) || double.IsInfinity(s)) s = 1.0;
                    sb[b] = Math.Min(sMax, Math.Max(sMin, s));
                }

                // Apply gains per owned bin; zero unowned if desired
                bool zeroOutOfBands = true;

                // DC
                {
                    int b0 = owner[0];
                    if (b0 >= 0)
                        S[0] = new Complex(S[0].Real * sb[b0], 0);
                    else if (zeroOutOfBands)
                        S[0] = Complex.Zero;
                    else
                        S[0] = new Complex(S[0].Real, 0);
                }

                // 1..half-1
                for (int k = 1; k < half; k++)
                {
                    int b = owner[k];
                    if (b >= 0)
                    {
                        double g = sb[b];
                        S[k] *= g;
                        S[N - k] = Complex.Conjugate(S[k]);
                    }
                    else
                    {
                        if (zeroOutOfBands)
                        {
                            S[k] = Complex.Zero;
                            S[N - k] = Complex.Zero;
                        }
                        else
                        {
                            S[N - k] = Complex.Conjugate(S[k]);
                        }
                    }
                }

                // Nyquist
                if (N % 2 == 0)
                {
                    int b = owner[half];
                    if (b >= 0)
                        S[half] = new Complex(S[half].Real * sb[b], 0);
                    else if (zeroOutOfBands)
                        S[half] = Complex.Zero;
                    else
                        S[half] = new Complex(S[half].Real, 0);
                }

                // IFFT and 1/N
                var y = IFFT_Real_General(S, threadId);
                double invN = 1.0 / N;
                int L = Math.Min(pulse.Length, y.Length);
                for (int i = 0; i < L; i++) pulse[i] = y[i] * invN;
            }

        /// <summary>
        /// Frequency domain convolution.
        /// </summary>
        /// <param name="SignalBuffer">the dry signal.</param>
        /// <param name="Filter">the pressure domain impulse response.</param>
        /// <returns>the convolved signal.</returns>
        public static float[] FFT_Convolution(double[] SignalBuffer, double[] Filter, int threadid)
            {
                if (SignalBuffer == null) return null;
                int minlength = SignalBuffer.Length > Filter.Length ? SignalBuffer.Length : Filter.Length;

                int W = (int)Math.Pow(2, Math.Ceiling(Math.Log(minlength, 2)));

                if (SignalBuffer.Length < W) Array.Resize(ref SignalBuffer, W);
                if (Filter.Length < W) Array.Resize(ref Filter, W);

                System.Numerics.Complex[] freq1 = FFT_General(SignalBuffer, threadid);
                System.Numerics.Complex[] freq2 = FFT_General(Filter, threadid);
                System.Numerics.Complex[] freq3 = new System.Numerics.Complex[W];

                for (int i = 0; i < freq1.Length; i++) freq3[i] = freq1[i] * freq2[i];

                double[] conv = IFFT_Real_General(freq3, threadid);

                float[] output = new float[conv.Length];
                //double mod = 1d / Math.Sqrt(conv.Length);
                double mod = 1d / conv.Length;
                for (int i = 0; i < conv.Length; i++) output[i] = (float)(conv[i] * mod);// * mod);

                double maxfilt = Filter.Max();
                double maxsig = SignalBuffer.Max();
                double max = conv.Max();
                double outmax = output.Max();
                max++;
                maxsig++;
                maxfilt++;
                return output;
            }

            /// <summary>
            /// Frequency domain convolution.
            /// </summary>
            /// <param name="SignalBuffer">the dry signal.</param>
            /// <param name="Filter">the pressure domain impulse response.</param>
            /// <returns>the convolved signal.</returns>
            public static double[] FFT_Convolution_double(double[] SignalBuffer, double[] Filter, int threadid)
            {
                if (SignalBuffer == null || Filter == null) return null;

                int outLength = SignalBuffer.Length + Filter.Length - 1;
                int W = (int)Math.Pow(2, Math.Ceiling(Math.Log(outLength, 2)));

                double[] paddedSignal = new double[W];
                double[] paddedFilter = new double[W];
                Array.Copy(SignalBuffer, paddedSignal, SignalBuffer.Length);
                Array.Copy(Filter, paddedFilter, Filter.Length);

                System.Numerics.Complex[] freq1 = FFT_General(paddedSignal, threadid);
                System.Numerics.Complex[] freq2 = FFT_General(paddedFilter, threadid);

                System.Numerics.Complex[] freqProduct = new System.Numerics.Complex[W];

                for (int i = 0; i < W; i++)
                    freqProduct[i] = freq1[i] * freq2[i];

                double[] conv = IFFT_Real_General(freqProduct, threadid);

                double invW = 1.0 / W;
                for (int i = 0; i < conv.Length; i++)
                    conv[i] *= invW;

                return conv.Take(outLength).ToArray();
            }

            /// <summary>
            /// Frequency domain deconvolution.
            /// </summary>
            /// <param name="Recording">the recorded signal</param>
            /// <param name="Signal">the signal used to excite the space.</param>
            /// <returns>the deconvolved IR (hopefully).</returns>
            public static double[] FFT_Deconvolution(double[] Recording, double[] Signal)
            {
                if (Recording == null) return null;
                int minlength = Recording.Length > Signal.Length ? Recording.Length : Signal.Length;

                int W = (int)Math.Pow(2, Math.Ceiling(Math.Log(minlength, 2)));

                if (Recording.Length < W) Array.Resize(ref Recording, W);
                if (Signal.Length < W) Array.Resize(ref Signal, W);

                System.Numerics.Complex[] Recording_FD = FFT_General(Recording, 0);
                System.Numerics.Complex[] Signal_FD = FFT_General(Signal, 0);

                Complex[] Quotient = new Complex[W];

                for (int f = 0; f < W; f++)
                {
                    Quotient[f] = Recording_FD[f] / Signal_FD[f];
                }

                double[] Complete = IFFT_Real_General(Quotient, 0);

                double[] signalout = new double[W];

                double maxsignal = Complete.Max();

                for (int q = 0; q < Recording.Length; q++) signalout[q] = (float)(Complete[q] * ((0.75) / maxsignal));

                //crop zeros from final signal 
                for (int q = signalout.Length - 1; q > 0; q--)
                {
                    if (signalout[q] != 0)
                    {
                        Array.Resize(ref signalout, q + 2);
                        break;
                    }
                }
                return signalout;
            }

            public static double[] Filter_Interpolation(double[] SWL, double[][] ETC, int SampleRate_IN, int SampleRate_Out, double Rho_C, IProgressFeedback VB = null)
            {
                double[][] SPLetc = new double[8][];
                double[] Total_E = new double[8];

                double[] time = new double[ETC[0].Length];
                double dtIn = 1.0f / SampleRate_IN;
                double dtOut = 1.0f / SampleRate_Out;
                for (int i = 1; i < time.Length; i++) time[i] = (double)i / SampleRate_IN;

                for (int oct = 0; oct < 8; oct++)
                {
                    SPLetc[oct] = new double[ETC[0].Length];
                    for (int i = 0; i < time.Length; i++)
                    {
                        Total_E[oct] += ETC[oct][i];
                        if (ETC[oct][i] > 0) SPLetc[oct][i] = Math.Log10(ETC[oct][i]);
                        else SPLetc[oct][i] = Math.Log10(1E-12);
                    }
                }

                int NewLength = (int)Math.Ceiling((double)(SampleRate_Out * ETC[0].Length) / SampleRate_IN);
                double[][] NewETC = new double[8][];
                double[] NewTE = new double[8];
                for (int oct = 0; oct < 8; oct++)
                {
                    MathNet.Numerics.Interpolation.CubicSpline CS = MathNet.Numerics.Interpolation.CubicSpline.InterpolateAkima(time, SPLetc[oct]);
                    NewETC[oct] = new double[NewLength];
                    for (int i = 0; i < NewLength; i++)
                    {
                        NewETC[oct][i] = Math.Pow(10, CS.Interpolate(i * dtOut));
                        NewTE[oct] += NewETC[oct][i];
                    }

                    for (int i = 0; i < NewLength; i++)
                    {
                        NewETC[oct][i] *= Total_E[oct] / NewTE[oct];
                    }
                }

                if (VB != null)
                {
                    VB.change_title("Interpolating to Pressure...");
                } 
                return ETCToFilter(NewETC, SWL, SampleRate_Out, SampleRate_Out);
            }

            public static class Wave
            {
                public static double[][] ReadtoDouble(string Path, bool Normalize, out int Sample_Frequency, bool tryunsupported = false)
                {
                    int[][] data = ReadtoInt(Path, out Sample_Frequency, tryunsupported);

                    double[][] signal = new double[data.Length][];

                    for (int c = 0; c < data.Length; c++)
                    {
                        signal[c] = new double[data[c].Length];
                        if (Normalize)
                        {   
                            if (data[c].Length == 0) continue;
                            long max = Math.Max((long)data[c].Max(), Math.Abs((long)data[c].Min()));
                            if (max == 0) continue;
                            for (int i = 0; i < data[c].Length; i++)
                            {
                                signal[c][i] = (double)data[c][i] / max;
                            }
                        }
                        else
                        {
                            for (int i = 0; i < data[c].Length; i++)
                            {
                                signal[c][i] = (double)data[c][i] / int.MaxValue;
                            }
                        }
                    }
                    return signal;
                }

                public static int[][] ReadtoInt(string Path, bool Normalize, out int Sample_Frequency, bool tryunsupported = false)
                {

                    int[][] data = ReadtoInt(Path, out Sample_Frequency, tryunsupported);

                    if (Normalize)
                    {
                        for (int c = 0; c < data.Length; c++)
                        {
                            if (data[c].Length == 0) continue;
                            long max = Math.Max((long)data[c].Max(), Math.Abs((long)data[c].Min()));
                            if (max == 0) continue;
                            double mod = (double)int.MaxValue / max;
                            for (int i = 0; i < data[c].Length; i++)
                            {
                                data[c][i] = (int)((double)data[c][i] * mod);
                            }
                        }
                    }

                    return data;
                }

                public static int[][] ReadtoInt(string Path, out int Sample_Frequency, bool try_unsupported_data = false)
                {
                    Sample_Frequency = 0;
                    using (System.IO.BinaryReader wav = new System.IO.BinaryReader(new System.IO.FileStream(Path, System.IO.FileMode.Open, System.IO.FileAccess.Read)))
                    {
                        string riffHeader = new string(wav.ReadChars(4));
                        long fileSize = wav.ReadUInt32();
                        long dataChunkLength = -1;

                        if (riffHeader == "RF64")
                        {
                            if (new string(wav.ReadChars(4)) != "WAVE") throw new FormatException("WAVE header not present.");
                            if (new string(wav.ReadChars(4)) != "ds64") throw new Exception("RF64 files must have ds64 chunks. This file lacks one.");
                            int chunkLength = wav.ReadInt32();
                            fileSize = wav.ReadInt64();
                            dataChunkLength = wav.ReadInt64();
                            wav.ReadInt64();
                            if (chunkLength > 24) wav.ReadBytes(chunkLength - 24);
                        }
                        else if (riffHeader == "RIFF")
                        {
                            if (new string(wav.ReadChars(4)) != "WAVE") throw new FormatException("WAVE header not present.");
                        }
                        else
                        {
                            throw new Exception("Wave files other than Riff or RF64 type not supported.");
                        }

                        long end = Math.Min(fileSize + 8, wav.BaseStream.Length);
                        UInt16 formatTag = 0;
                        Int16 noOfChannels = 0;
                        Int16 blockAlign = 0;
                        Int16 bitsPerSample = 0;
                        long dataStart = -1;

                        while (wav.BaseStream.Position + 8 <= end)
                        {
                            string chunkId = new string(wav.ReadChars(4));
                            UInt32 chunkLength = wav.ReadUInt32();
                            long nextChunk = wav.BaseStream.Position + chunkLength + (chunkLength % 2);

                            if (chunkId == "fmt ")
                            {
                                if (chunkLength < 16) throw new Exception("Invalid format chunk...");
                                formatTag = wav.ReadUInt16();
                                noOfChannels = wav.ReadInt16();
                                Sample_Frequency = wav.ReadInt32();
                                wav.ReadInt32();
                                blockAlign = wav.ReadInt16();
                                bitsPerSample = wav.ReadInt16();
                            }
                            else if (chunkId == "data")
                            {
                                dataStart = wav.BaseStream.Position;
                                dataChunkLength = dataChunkLength >= 0 ? dataChunkLength : chunkLength;
                                break;
                            }

                            wav.BaseStream.Position = Math.Min(nextChunk, wav.BaseStream.Length);
                        }

                        if (formatTag == 0 || noOfChannels <= 0 || bitsPerSample <= 0)
                            throw new Exception("Invalid wave format information...");
                        if (dataStart < 0)
                            throw new Exception("Wave data chunk not found.");
                        if (formatTag != 1 && formatTag != 3)
                            throw new Exception("Only PCM and IEEE float wave data are supported.");

                        int bytesPerSample = bitsPerSample / 8;
                        if (bytesPerSample <= 0 || bitsPerSample % 8 != 0)
                            throw new Exception("Unsupported wave bit depth.");

                        int frameSize = blockAlign > 0 ? blockAlign : bytesPerSample * noOfChannels;
                        long readableBytes = Math.Min(dataChunkLength, wav.BaseStream.Length - dataStart);
                        int sampleCount = (int)(readableBytes / frameSize);
                        int[][] data = new int[noOfChannels][];
                        for (int c = 0; c < noOfChannels; c++) data[c] = new int[sampleCount];

                        for (int i = 0; i < sampleCount; i++)
                        {
                            for (int c = 0; c < noOfChannels; c++)
                            {
                                data[c][i] = formatTag == 3
                                    ? ReadIeeeFloatSampleAsInt(wav, bitsPerSample)
                                    : ReadPcmSampleAsInt(wav, bitsPerSample);
                            }

                            int padBytes = frameSize - bytesPerSample * noOfChannels;
                            if (padBytes > 0) wav.ReadBytes(padBytes);
                        }

                        return data;
                    }
                }

                private static int ReadPcmSampleAsInt(System.IO.BinaryReader wav, int bitsPerSample)
                {
                    switch (bitsPerSample)
                    {
                        case 8:
                            return (wav.ReadByte() - 128) << 24;
                        case 16:
                            return wav.ReadInt16() << 16;
                        case 24:
                            int sample24 = wav.ReadByte() | (wav.ReadByte() << 8) | (wav.ReadByte() << 16);
                            if ((sample24 & 0x800000) != 0) sample24 |= unchecked((int)0xFF000000);
                            return sample24 << 8;
                        case 32:
                            return wav.ReadInt32();
                        default:
                            throw new Exception("Unsupported PCM wave bit depth.");
                    }
                }

                private static int ReadIeeeFloatSampleAsInt(System.IO.BinaryReader wav, int bitsPerSample)
                {
                    double sample;
                    switch (bitsPerSample)
                    {
                        case 32:
                            sample = wav.ReadSingle();
                            break;
                        case 64:
                            sample = wav.ReadDouble();
                            break;
                        default:
                            throw new Exception("Unsupported IEEE float wave bit depth.");
                    }

                    if (sample > 1.0) sample = 1.0;
                    if (sample < -1.0) sample = -1.0;
                    return (int)(sample * int.MaxValue);
                }

                public static bool Write(float[][] Unit_signal, int sample_frequency, string Path, int bitrate = 32)
                {
                    int datalength = (bitrate / 8) * Unit_signal.Length * Unit_signal[0].Length;

                    //Open a stream.
                    System.IO.BinaryWriter wav = new System.IO.BinaryWriter(new System.IO.FileStream(Path, System.IO.FileMode.Create));
                    wav.Write("RIFF".ToCharArray());//4
                    wav.Write((UInt32)datalength + 32);//Filesize//4
                    wav.Write("WAVE".ToCharArray());//4
                    wav.Write("fmt ".ToCharArray());//4
                    wav.Write(bitrate==32?(UInt32)18:(UInt32)16);//Chunk Length//4
                    wav.Write(bitrate==32?(UInt16)3:(UInt16)1);//Format Tag//2
                    wav.Write((Int16)Unit_signal.Length);//Number of channels//2
                    wav.Write((Int32)sample_frequency);//Sample Frequency//4
                    wav.Write((Int32)(sample_frequency * (bitrate / 8) * Unit_signal.Length));// Bytes per second//4
                    wav.Write((Int16)((bitrate / 8) * Unit_signal.Length));//Block Align//2
                    wav.Write((Int16)bitrate);//Bits per sample//2
                    if (bitrate ==32) wav.Write((Int16)0); //cbSize//2
                    //wav.Write("fact");
                    //wav.Write((Int32)4);//ChunkSize//4
                    //wav.Write((Int32)Unit_signal.Length * Unit_signal[0].Length);//No_of_channles * No_of_Samples//4
                    wav.Write("data".ToCharArray());//4
                    wav.Write((UInt32) datalength);//Length of data portion of file.//4
                    bool clipped = false;

                    switch (bitrate)
                    {
                        case 32:
                            for (int i = 0; i < Unit_signal[0].Length; i++)
                            {
                                for (int c = 0; c < Unit_signal.Length; c++)
                                {
                                    clipped = clipped || Math.Abs(Unit_signal[c][i]) >= 1;
                                    wav.Write(Unit_signal[c][i]);
                                }
                            }
                            break;
                        case 24:
                            for (int i = 0; i < Unit_signal[0].Length; i++)
                            {
                                for (int c = 0; c < Unit_signal.Length; c++)
                                {
                                    float sample = Unit_signal[c][i];
                                    clipped = clipped || Math.Abs(sample) > 1.0f;
                                    sample = Math.Max(-1.0f, Math.Min(1.0f, sample));
                                    Int32 v = (Int32)(sample * 8388607.0f);
                                    wav.Write((byte)(v & 0xFF));
                                    wav.Write((byte)((v >> 8) & 0xFF));
                                    wav.Write((byte)((v >> 16) & 0xFF));
                                }
                            }
                            break;
                        case 16:
                            for (int i = 0; i < Unit_signal[0].Length; i++)
                            {
                                for (int c = 0; c < Unit_signal.Length; c++)
                                {
                                    float sample = Unit_signal[c][i];
                                    clipped = clipped || Math.Abs(sample) > 1.0f;
                                    sample = Math.Max(-1.0f, Math.Min(1.0f, sample));
                                    Int16 v = (Int16)(sample * Int16.MaxValue);
                                    wav.Write(v);
                                }
                            }
                            break;
                        default:
                            wav.Close();
                            throw new Exception("invalid bitrate");
                    }
                    wav.Close();

                    return !clipped;
                }
            }
        }
        public sealed class BinauralBuffer
        {
            public int SampleRate { get; set; }
            public float[] Left { get; set; } = Array.Empty<float>();
            public float[] Right { get; set; } = Array.Empty<float>();
        }
        public sealed class HrtfRenderRequest
        {
            public int ReceiverId { get; set; }
            public double AzimuthDeg { get; set; }
            public double AltitudeDeg { get; set; }
            public bool StartAtZero { get; set; }
            public bool Flat { get; set; }
            public bool Auto { get; set; }
            public Pachyderm_Acoustic.Audio.SystemResponseCompensation.SystemCompensationSettings Compensation { get; set; }
        }
    }

    /// <summary>Shared source phase references, prepared before tracing coherent speaker paths.</summary>
    public sealed class Coherent_Source_Waveforms : IDisposable
    {
        private const int Length = 16384;
        private const int SampleRate = 44100;
        private readonly double[][] spectra;
        private readonly long[] offsets;
        private readonly Audio.Pach_SP.DSP_System phaseSystem;
        private FileStream file;
        private MemoryMappedFile mapping;
        private MemoryMappedViewAccessor view;
        public int BandCount { get; private set; }
        internal double TimeOriginSeconds { get { return phaseSystem is Audio.Pach_SP.Linear_Phase_System ? Length * .5 / SampleRate : 0; } }

        public Coherent_Source_Waveforms(SourceCluster source, bool thirdOctave)
            : this(source.Sources.Select(s => s.IsSpeaker ? Utilities.AcousticalMath.ConvertBandEnergy(s.SoundPower, thirdOctave).Select(Math.Sqrt).ToArray() : null).ToArray(), Audio.Pach_SP.Filter)
        { }

        private Coherent_Source_Waveforms(double[][] spectra, Audio.Pach_SP.DSP_System phaseSystem)
        {
            this.spectra = spectra;
            this.phaseSystem = phaseSystem;
            BandCount = spectra.First(s => s != null).Length;
            offsets = new long[spectra.Length];
            long capacity = 0;
            var references = new System.Collections.Generic.Dictionary<string, long>();
            for (int source = 0; source < spectra.Length; source++)
            {
                if (spectra[source] == null) continue;
                string key = string.Join(",", Normalized_Spectrum(spectra[source]).Select(p => p.ToString("R", System.Globalization.CultureInfo.InvariantCulture)));
                if (!references.TryGetValue(key, out offsets[source]))
                {
                    offsets[source] = capacity;
                    references.Add(key, capacity);
                    capacity += (long)BandCount * Length * sizeof(double);
                }
            }
            try
            {
                string path = Path.Combine(Path.GetTempPath(), "Pachyderm-source-" + Guid.NewGuid().ToString("N") + ".tmp");
                file = new FileStream(path, FileMode.CreateNew, FileAccess.ReadWrite, FileShare.Read | FileShare.Delete, 4096, FileOptions.DeleteOnClose);
                file.SetLength(capacity);
                mapping = MemoryMappedFile.CreateFromFile(file, null, capacity, MemoryMappedFileAccess.ReadWrite, HandleInheritability.None, true);
                view = mapping.CreateViewAccessor(0, capacity, MemoryMappedFileAccess.ReadWrite);
                var prepared = new System.Collections.Generic.HashSet<long>();
                for (int source = 0; source < spectra.Length; source++)
                {
                    if (spectra[source] == null || !prepared.Add(offsets[source])) continue;
                    double[] response = Source_Reference(source, 0);
                    for (int band = 0; band < BandCount; band++)
                    {
                        double[] kernel = Band_Kernel(response, band, 0);
                        view.WriteArray(offsets[source] + (long)band * Length * sizeof(double), kernel, 0, Length);
                    }
                }
            }
            catch { Dispose(); throw; }
        }

        /// <summary>Apply received amplitudes and source/path delay to the fixed source phase.</summary>
        internal double[] Response(int source, double[] pressure, int band, double[] delays, double fraction, int sampleRate, int thread)
        {
            if (source < 0 || source >= spectra.Length || spectra[source] == null) throw new ArgumentOutOfRangeException(nameof(source));
            if (pressure.Length != BandCount) throw new ArgumentException("Source and path band counts must match.", nameof(pressure));
            double[] result = new double[1];
            double[] reference = null;
            int first = band < BandCount ? band : 0, last = band < BandCount ? band + 1 : BandCount;
            for (int b = first; b < last; b++)
            {
                if (pressure[b] == 0) continue;
                double[] kernel;
                if (view != null)
                {
                    kernel = new double[Length];
                    view.ReadArray(offsets[source] + (long)b * Length * sizeof(double), kernel, 0, Length);
                }
                else
                {
                    // Completed simulations retain only source descriptors; later edits can reconstruct the reference.
                    reference ??= Source_Reference(source, thread);
                    kernel = Band_Kernel(reference, b, thread);
                }
                if (sampleRate != SampleRate)
                {
                    kernel = Audio.Pach_SP.Resample(kernel, SampleRate, sampleRate, thread, false);
                    Normalize_Kernel(kernel);
                }
                kernel = Audio.Pach_SP.Fractional_Delay(kernel, delays, fraction, sampleRate, thread);
                if (result.Length < kernel.Length) Array.Resize(ref result, kernel.Length);
                for (int i = 0; i < kernel.Length; i++) result[i] += kernel[i] * pressure[b];
            }
            return result;
        }

        private double[] Source_Reference(int source, int thread)
        {
            return phaseSystem.Transfer_Function(Normalized_Spectrum(spectra[source]), SampleRate, Length, thread);
        }

        private static double[] Normalized_Spectrum(double[] spectrum)
        {
            double maximum = spectrum.Max();
            return spectrum.Select(p => maximum > 0 ? p / maximum : 0).ToArray();
        }

        private double[] Band_Kernel(double[] reference, int band, int thread)
        {
            double[] kernel = BandCount == 24
                ? Audio.Pach_SP.FIR_Third_Bandpass(reference, band, SampleRate, thread)
                : Audio.Pach_SP.FIR_Bandpass(reference, band, SampleRate, thread);
            Normalize_Kernel(kernel);
            return kernel;
        }

        private static void Normalize_Kernel(double[] kernel)
        {
            double norm = Math.Sqrt(kernel.Sum(p => p * p));
            if (norm > 0) for (int i = 0; i < kernel.Length; i++) kernel[i] /= norm;
        }

        internal void Write_Data(BinaryWriter writer)
        {
            writer.Write(phaseSystem is Audio.Pach_SP.Linear_Phase_System);
            writer.Write(BandCount);
            writer.Write(spectra.Length);
            foreach (double[] spectrum in spectra)
            {
                writer.Write(spectrum != null);
                if (spectrum != null) foreach (double pressure in spectrum) writer.Write(pressure);
            }
        }

        internal static Coherent_Source_Waveforms Read_Data(BinaryReader reader)
        {
            bool linear = reader.ReadBoolean();
            int bands = reader.ReadInt32(), count = reader.ReadInt32();
            if ((bands != 8 && bands != 24) || count < 1 || count > 100000) throw new InvalidDataException("Invalid coherent source reference dimensions.");
            double[][] spectra = new double[count][];
            for (int i = 0; i < count; i++)
                if (reader.ReadBoolean())
                {
                    spectra[i] = new double[bands];
                    for (int band = 0; band < bands; band++) spectra[i][band] = reader.ReadDouble();
                    if (spectra[i].Any(p => p < 0 || double.IsNaN(p) || double.IsInfinity(p))) throw new InvalidDataException("Invalid coherent source reference spectrum.");
                }
            if (!spectra.Any(s => s != null)) throw new InvalidDataException("No coherent speaker references.");
            return new Coherent_Source_Waveforms(spectra, linear ? (Audio.Pach_SP.DSP_System)new Audio.Pach_SP.Linear_Phase_System() : new Audio.Pach_SP.Minimum_Phase_System());
        }

        public void Dispose()
        {
            view?.Dispose(); view = null;
            mapping?.Dispose(); mapping = null;
            file?.Dispose(); file = null;
        }
    }
}
