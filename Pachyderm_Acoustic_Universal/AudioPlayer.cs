// SPDX-License-Identifier: GPL-3.0-or-later
using System;
using System.IO;
using System.Runtime.InteropServices;
using System.Threading;
using Microsoft.Win32.SafeHandles;

namespace Pachyderm_Acoustic.Audio
{
    /// <summary>One independent preview on the default output device. Playback runs on miniaudio's audio thread.</summary>
    public sealed class AudioPlayer : IDisposable
    {
        private readonly object gate = new();
        private readonly Timer completion;
        private PlaybackHandle current;
        private bool disposed;
        private bool paused;
        private bool loop;
        private float gainDb;

        public AudioPlayer()
        {
            // A looping or paused preview must not keep an abandoned player alive.
            completion = new Timer(CheckEnd, new WeakReference<AudioPlayer>(this), Timeout.Infinite, Timeout.Infinite);
        }

        public bool IsPlaying
        {
            get { lock (gate) return current != null && !paused && Native.pach_ended(current) == 0; }
        }

        public bool Loop
        {
            get { lock (gate) return loop; }
            set
            {
                lock (gate)
                {
                    loop = value;
                    if (current != null) Native.pach_loop(current, value ? 1 : 0);
                }
            }
        }

        /// <summary>One gain for all channels. Zero dB preserves the rendered level.</summary>
        public float GainDb
        {
            get { lock (gate) return gainDb; }
            set
            {
                float volume = MathF.Pow(10, value / 20);
                if (!float.IsFinite(value) || !float.IsFinite(volume))
                    throw new ArgumentOutOfRangeException(nameof(value));
                lock (gate)
                {
                    gainDb = value;
                    if (current != null) Native.pach_volume(current, volume);
                }
            }
        }

        public void Play(string wavePath)
        {
            string path = Path.GetFullPath(wavePath);
            if (!File.Exists(path)) throw new FileNotFoundException("Wave file not found.", path);
            Start(path, null, 0, 0);
        }

        /// <summary>Play channel-major samples without normalizing or spatializing them again.</summary>
        public void Play(float[][] signal, int sampleRate)
        {
            ArgumentNullException.ThrowIfNull(signal);
            if (sampleRate <= 0) throw new ArgumentOutOfRangeException(nameof(sampleRate));
            if (signal.Length is < 1 or > 2)
                throw new ArgumentException("Preview requires mono or stereo. Decode spatial audio before playback.", nameof(signal));

            int frames = signal[0]?.Length ?? 0;
            if (frames == 0) throw new ArgumentException("No samples to play.", nameof(signal));
            var samples = new float[checked(frames * signal.Length)];
            for (int channel = 0; channel < signal.Length; channel++)
            {
                if (signal[channel]?.Length != frames)
                    throw new ArgumentException("All channels must have the same length.", nameof(signal));
                for (int i = 0; i < frames; i++)
                {
                    float sample = signal[channel][i];
                    if (!float.IsFinite(sample))
                        throw new ArgumentException("Audio samples must be finite.", nameof(signal));
                    samples[i * signal.Length + channel] = sample;
                }
            }
            Start(null, samples, signal.Length, sampleRate);
        }

        private void Start(string path, float[] samples, int channels, int rate)
        {
            lock (gate)
            {
                if (disposed) throw new ObjectDisposedException(nameof(AudioPlayer));
                StopCore();
                int frames = samples == null ? 0 : samples.Length / channels;
                Check(Native.pach_open(out var handle, path, samples, frames, channels, rate));
                try
                {
                    Native.pach_loop(handle, loop ? 1 : 0);
                    Native.pach_volume(handle, MathF.Pow(10, gainDb / 20));
                    Check(Native.pach_start(handle));
                    completion.Change(100, 100);
                    current = handle;
                }
                catch
                {
                    handle.Dispose();
                    throw;
                }
            }
        }

        public void Pause()
        {
            lock (gate)
            {
                if (current == null || paused) return;
                Check(Native.pach_pause(current));
                completion.Change(Timeout.Infinite, Timeout.Infinite);
                paused = true;
            }
        }

        public void Resume()
        {
            lock (gate)
            {
                if (!paused) return;
                Check(Native.pach_start(current));
                completion.Change(100, 100);
                paused = false;
            }
        }

        public void Seek(TimeSpan position)
        {
            if (position < TimeSpan.Zero) throw new ArgumentOutOfRangeException(nameof(position));
            lock (gate)
            {
                if (current != null) Check(Native.pach_seek(current, (float)position.TotalSeconds));
            }
        }

        // Device teardown must never run inside the audio callback.
        private static void CheckEnd(object state)
        {
            if (!((WeakReference<AudioPlayer>)state).TryGetTarget(out var player)) return;
            lock (player.gate)
            {
                if (player.current != null && !player.paused && Native.pach_ended(player.current) != 0)
                    player.StopCore();
            }
        }

        public void Stop()
        {
            lock (gate) StopCore();
        }

        private void StopCore()
        {
            if (current == null) return;
            completion.Change(Timeout.Infinite, Timeout.Infinite);
            current.Dispose();
            current = null;
            paused = false;
        }

        public void Dispose()
        {
            lock (gate)
            {
                if (disposed) return;
                StopCore();
                completion.Dispose();
                disposed = true;
            }
        }

        private static void Check(int result)
        {
            if (result == 0) return;
            string message = Marshal.PtrToStringUTF8(Native.pach_error(result));
            throw new InvalidOperationException($"Audio playback failed. {message} ({result})");
        }

        private sealed class PlaybackHandle : SafeHandleZeroOrMinusOneIsInvalid
        {
            public PlaybackHandle() : base(true) { }

            protected override bool ReleaseHandle()
            {
                Native.pach_close(handle);
                return true;
            }
        }

        private static class Native
        {
            private const string Library = "pach_miniaudio";

            [DllImport(Library, CallingConvention = CallingConvention.Cdecl)]
            internal static extern int pach_open(out PlaybackHandle player,
                [MarshalAs(UnmanagedType.LPUTF8Str)] string path, [In] float[] samples, int frames, int channels, int rate);
            [DllImport(Library, CallingConvention = CallingConvention.Cdecl)]
            internal static extern void pach_close(IntPtr player);
            [DllImport(Library, CallingConvention = CallingConvention.Cdecl)]
            internal static extern IntPtr pach_error(int result);
            [DllImport(Library, CallingConvention = CallingConvention.Cdecl)]
            internal static extern int pach_start(PlaybackHandle player);
            [DllImport(Library, CallingConvention = CallingConvention.Cdecl)]
            internal static extern int pach_pause(PlaybackHandle player);
            [DllImport(Library, CallingConvention = CallingConvention.Cdecl)]
            internal static extern int pach_ended(PlaybackHandle player);
            [DllImport(Library, CallingConvention = CallingConvention.Cdecl)]
            internal static extern void pach_volume(PlaybackHandle player, float volume);
            [DllImport(Library, CallingConvention = CallingConvention.Cdecl)]
            internal static extern void pach_loop(PlaybackHandle player, int loop);
            [DllImport(Library, CallingConvention = CallingConvention.Cdecl)]
            internal static extern int pach_seek(PlaybackHandle player, float seconds);
        }
    }
}
