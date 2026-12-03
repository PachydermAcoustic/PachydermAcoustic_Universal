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
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Net.Http;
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

            string executable = OperatingSystem.IsWindows() ? "ffmpeg.exe" : "ffmpeg";
            string destination = Path.Combine(directory, executable);
            string staging = Path.Combine(directory, ".ffmpeg-" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(staging);
            try
            {
                string archivePath = Path.Combine(staging, "ffmpeg.zip");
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
                        throw new IOException("The FFmpeg download timed out. Check your internet connection and try again.", error);
                    }
                    catch (HttpRequestException error)
                    {
                        string reason = error.StatusCode.HasValue
                            ? "The FFmpeg download server returned HTTP " + (int)error.StatusCode.Value + "."
                            : "Could not download FFmpeg. Check your internet connection and try again.";
                        throw new IOException(reason, error);
                    }

                    archiveFile.Position = 0;
                    byte[] hash = await SHA256.HashDataAsync(archiveFile, cancellationToken).ConfigureAwait(false);
                    if (!Convert.ToHexString(hash).Equals(sha256, StringComparison.OrdinalIgnoreCase))
                        throw new InvalidDataException("The FFmpeg download failed its SHA-256 check.");
                }

                string stagedExecutable = Path.Combine(staging, executable);
                using (var archive = ZipFile.OpenRead(archivePath))
                {
                    ZipArchiveEntry entry = archive.Entries.SingleOrDefault(file => file.Name == executable);
                    if (entry == null) throw new InvalidDataException("The FFmpeg archive did not contain " + executable + ".");
                    using var input = entry.Open();
                    using var output = File.Create(stagedExecutable);
                    await input.CopyToAsync(output, cancellationToken).ConfigureAwait(false);
                }

                if (!OperatingSystem.IsWindows())
                    File.SetUnixFileMode(stagedExecutable, UnixFileMode.UserRead | UnixFileMode.UserWrite | UnixFileMode.UserExecute);
                File.Move(stagedExecutable, destination, overwrite: true);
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
