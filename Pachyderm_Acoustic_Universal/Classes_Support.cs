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
using System.Formats.Tar;
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Net.Http;
using System.Reflection;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Security.Cryptography;
using System.Threading;
using System.Threading.Tasks;

namespace Pachyderm_Acoustic
{
    public static class Support
    {
        /// <summary>Downloads and verifies FFmpeg for this platform, then returns its installed path.</summary>
        public static async Task<string> DownloadFFMPEGAsync(string directory, CancellationToken cancellationToken = default)
        {
            const string builds = "https://ffmpeg.martin-riedl.de/download/";
            // Windows builds: https://github.com/GyanD/codexffmpeg/releases/tag/9.1
            // macOS and Linux builds: https://ffmpeg.martin-riedl.de/
            var (url, sha256) = (OperatingSystem.IsWindows(), OperatingSystem.IsMacOS(), OperatingSystem.IsLinux(), RuntimeInformation.OSArchitecture) switch
            {
                (true, _, _, Architecture.X64 or Architecture.Arm64) =>
                    ("https://github.com/GyanD/codexffmpeg/releases/download/9.1/ffmpeg-9.1-essentials_build.zip",
                    "b9bbbb3acece000cbeec994f856649354e52c773807841e78908374b24d658fd"),
                (_, true, _, Architecture.X64) => (builds + "macos/amd64/1795212433_9.1/ffmpeg.zip",
                    "35b3d82cccc2c1d644d49d15f5e57eb913a08ef68f798042c90eecec62c51f1e"),
                (_, true, _, Architecture.Arm64) => (builds + "macos/arm64/1795207104_9.1/ffmpeg.zip",
                    "1f66e9a690a7f1c9e60b012379f8869c11818d1797f45b21dbb2f2564ba61ae1"),
                (_, _, true, Architecture.X64) => (builds + "linux/amd64/1795205506_9.1/ffmpeg.zip",
                    "707d4fa675932cc310e39e1506ac9224049786119689e345fed1c453a8a0896e"),
                (_, _, true, Architecture.Arm64) => (builds + "linux/arm64/1795204341_9.1/ffmpeg.zip",
                    "e42242dd20b01cf9fe6cff1902b6e5e72be07c2b551d95abc8f332cdb0ff7d86"),
                _ => throw new PlatformNotSupportedException("Automatic FFmpeg downloads are unavailable for this operating system and processor.")
            };

            return await DownloadArchiveEntryAsync(url, sha256, directory,
                OperatingSystem.IsWindows() ? "ffmpeg.exe" : "ffmpeg", "FFmpeg", cancellationToken).ConfigureAwait(false);
        }

        private const string FftwWindowsVersion = "3.3.5";
        private const string FftwUnixRelease = "3.3.12";
        private const string FftwArchive = "https://www.fftw.org/pub/fftw/fftw-3.3.5-dll64.zip";
        private const string FftwArchiveHash = "CFD88DC0E8D7001115EA79E069A2C695D52C8947F5B4F3B7AC54A192756F439F";
        private const string FftwDouble = "libfftw3-3.dll";
        private const string FftwSingle = "libfftw3f-3.dll";
        private static readonly object FftwLoadLock = new object();
        private static IntPtr fftwDoubleHandle;
        private static IntPtr fftwSingleHandle;

        /// <summary>Downloads and verifies the requested FFTW library if it is missing.</summary>
        public static async Task<string> DownloadFFTWAsync(string directory, bool singlePrecision = false,
            CancellationToken cancellationToken = default)
        {
            Architecture architecture = RuntimeInformation.ProcessArchitecture;
            bool windows = OperatingSystem.IsWindows();
            bool mac = OperatingSystem.IsMacOS();
            string rid = RuntimeInformation.RuntimeIdentifier;
            bool musl = OperatingSystem.IsLinux() && (rid.Contains("musl", StringComparison.OrdinalIgnoreCase)
                || rid.StartsWith("alpine", StringComparison.OrdinalIgnoreCase));

            var (platform, hash) = (windows, mac, OperatingSystem.IsLinux(), musl, architecture) switch
            {
                (true, _, _, _, Architecture.X64) => ("", FftwArchiveHash),
                (_, true, _, _, Architecture.X64) => ("x86_64-apple-darwin", "3c38a6559e76254490eed78c3961e050ba50a9369db222981206b776ccf0735a"),
                (_, true, _, _, Architecture.Arm64) => ("aarch64-apple-darwin", "8da4beb8abe735cb2c9e7ef17f8f000d0ffbeccda1377d4939558dbccdd53655"),
                (_, _, true, false, Architecture.X64) => ("x86_64-linux-gnu", "c53bf7ff79cabbd65a25e3e7fb7b69cf010f4d22dc1fe2667efffd0d9709a2a1"),
                (_, _, true, false, Architecture.Arm64) => ("aarch64-linux-gnu", "fb560560d7502731caa09cce1e825487ab2ecd44ebe20735c18ba7654358108f"),
                (_, _, true, true, Architecture.X64) => ("x86_64-linux-musl", "2887b0136bf875cf37bc19bd698b87e1d719347fb658d80c9ead486fe482d348"),
                (_, _, true, true, Architecture.Arm64) => ("aarch64-linux-musl", "ccf3c93ef0e1d77e326649c51564c5b66b896877be3eed42968bf0d1b849bfab"),
                _ => throw new PlatformNotSupportedException("Automatic FFTW downloads are unavailable for this operating system and processor.")
            };

            // The Unix package release builds FFTW 3.3.11.
            string unixLibrary = singlePrecision ? "libfftw3f" : "libfftw3";
            string library = windows ? (singlePrecision ? FftwSingle : FftwDouble)
                : unixLibrary + (mac ? ".3.dylib" : ".so.3");
            string destination = Path.Combine(directory, library);
            if (File.Exists(destination)) return destination;

            string url = windows ? FftwArchive
                : $"https://github.com/JuliaBinaryWrappers/FFTW_jll.jl/releases/download/FFTW-v{FftwUnixRelease}+0/FFTW.v{FftwUnixRelease}.{platform}.tar.gz";
            string tarEntry = windows ? null : "lib/" + library + (mac ? "" : ".7.11");
            return await DownloadArchiveEntryAsync(url, hash, directory, library, "FFTW", cancellationToken,
                overwrite: false, tarEntry: tarEntry).ConfigureAwait(false);
        }

        [ModuleInitializer]
        internal static void RegisterFftwResolver()
        {
            if ((OperatingSystem.IsWindows() && RuntimeInformation.ProcessArchitecture == Architecture.X64)
                || OperatingSystem.IsMacOS() || OperatingSystem.IsLinux())
                NativeLibrary.SetDllImportResolver(typeof(Support).Assembly, ResolveFftw);
        }

        private static IntPtr ResolveFftw(string name, Assembly assembly, DllImportSearchPath? searchPath)
        {
            if (name != FftwDouble && name != FftwSingle) return IntPtr.Zero;
            bool singlePrecision = name == FftwSingle;

            lock (FftwLoadLock)
            {
                ref IntPtr handle = ref (singlePrecision ? ref fftwSingleHandle : ref fftwDoubleHandle);
                if (handle != IntPtr.Zero) return handle;
                if (NativeLibrary.TryLoad(name, assembly, searchPath, out handle)) return handle;

                bool windows = OperatingSystem.IsWindows();
                if (!windows)
                {
                    string library = singlePrecision ? "libfftw3f" : "libfftw3";
                    string[] candidates = OperatingSystem.IsMacOS()
                        ? new[] { library + ".3.dylib", library + ".dylib", "/opt/homebrew/lib/" + library + ".3.dylib", "/usr/local/lib/" + library + ".3.dylib" }
                        : new[] { library + ".so.3", library + ".so" };
                    foreach (string candidate in candidates)
                        if (NativeLibrary.TryLoad(candidate, assembly, searchPath, out handle))
                            return handle;
                }

                string cacheVersion = windows ? FftwWindowsVersion
                    : FftwUnixRelease + "-" + RuntimeInformation.RuntimeIdentifier + "-" + RuntimeInformation.ProcessArchitecture;
                string directory = Path.Combine(System.Environment.GetFolderPath(System.Environment.SpecialFolder.LocalApplicationData),
                    "Pachyderm", "fftw", cacheVersion);
                // The native resolver is synchronous. The downloader does not capture the caller's context.
                string path = DownloadFFTWAsync(directory, singlePrecision).GetAwaiter().GetResult();
                handle = NativeLibrary.Load(path);
                return handle;
            }
        }

        private static async Task<string> DownloadArchiveEntryAsync(string url, string sha256, string directory,
            string fileName, string product, CancellationToken cancellationToken, bool overwrite = true, string tarEntry = null)
        {
            string destination = Path.Combine(directory, fileName);
            string staging = Path.Combine(directory, "." + product.ToLowerInvariant() + "-" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(staging);
            try
            {
                string archivePath = Path.Combine(staging, product.ToLowerInvariant() + ".zip");
                using (var client = new HttpClient(new SocketsHttpHandler { ConnectTimeout = TimeSpan.FromSeconds(10) }))
                using (var timeout = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken))
                using (var archiveFile = File.Create(archivePath))
                {
                    timeout.CancelAfter(TimeSpan.FromMinutes(3));
                    try
                    {
                        using var response = await client.GetAsync(url, HttpCompletionOption.ResponseHeadersRead, timeout.Token).ConfigureAwait(false);
                        response.EnsureSuccessStatusCode();
                        await response.Content.CopyToAsync(archiveFile, timeout.Token).ConfigureAwait(false);
                    }
                    catch (OperationCanceledException error) when (!cancellationToken.IsCancellationRequested)
                    {
                        throw new IOException("The " + product + " download timed out. Check your internet connection and try again.", error);
                    }
                    catch (HttpRequestException error)
                    {
                        string reason = error.StatusCode.HasValue
                            ? "The " + product + " download server returned HTTP " + (int)error.StatusCode.Value + "."
                            : "Could not download " + product + ". Check your internet connection and try again.";
                        throw new IOException(reason, error);
                    }

                    archiveFile.Position = 0;
                    byte[] hash = await SHA256.HashDataAsync(archiveFile, cancellationToken).ConfigureAwait(false);
                    if (!Convert.ToHexString(hash).Equals(sha256, StringComparison.OrdinalIgnoreCase))
                        throw new InvalidDataException("The " + product + " download failed its SHA-256 check.");
                }

                string stagedFile = Path.Combine(staging, fileName);
                if (tarEntry != null)
                {
                    using var archive = File.OpenRead(archivePath);
                    using var gzip = new GZipStream(archive, CompressionMode.Decompress);
                    using var reader = new TarReader(gzip);
                    TarEntry entry;
                    do { entry = reader.GetNextEntry(); }
                    while (entry != null && entry.Name != tarEntry);
                    if (entry?.DataStream == null ||
                        (entry.EntryType != TarEntryType.RegularFile && entry.EntryType != TarEntryType.V7RegularFile))
                        throw new InvalidDataException("The " + product + " archive did not contain " + tarEntry + ".");
                    using var output = File.Create(stagedFile);
                    await entry.DataStream.CopyToAsync(output, cancellationToken).ConfigureAwait(false);
                }
                else
                using (var archive = ZipFile.OpenRead(archivePath))
                {
                    ZipArchiveEntry entry = archive.Entries.SingleOrDefault(file => file.Name == fileName);
                    if (entry == null) throw new InvalidDataException("The " + product + " archive did not contain " + fileName + ".");
                    using var input = entry.Open();
                    using var output = File.Create(stagedFile);
                    await input.CopyToAsync(output, cancellationToken).ConfigureAwait(false);
                }

                if (!OperatingSystem.IsWindows())
                    File.SetUnixFileMode(stagedFile, UnixFileMode.UserRead | UnixFileMode.UserWrite | UnixFileMode.UserExecute);
                try { File.Move(stagedFile, destination, overwrite); }
                catch (IOException) when (!overwrite && File.Exists(destination)) { }
                return destination;
            }
            finally
            {
                try { Directory.Delete(staging, recursive: true); }
                catch (IOException) { }
                catch (UnauthorizedAccessException) { }
            }
        }
    }
}
