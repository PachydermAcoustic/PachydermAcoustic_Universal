using System;
using System.Diagnostics;
using Eto.Forms;

namespace Pachyderm_Acoustic.Utilities
{
    public static class PachydermHelp
    {
        public static ButtonMenuItem[] CreateItems(Action about, Action ask = null, Action findHrtf = null)
        {
            return new[]
            {
                Item("About Pachyderm...", about),
                Item("About ORASE...", (() => Open("https://www.orase.org/"))),
                Item("Learn Pachyderm...", (() => Open("https://www.orase.org/documentation"))),
                Item("Find Anechoic Audio...", (() => Open("https://www.orase.org/anechoic-audio"))),
                Item("Find CLF Files...", (() => Open("http://www.clfgroup.org/clfdocuments.htm"))),
                Item("Find HRTF Files...", findHrtf ?? (() => Open("https://www.sofaconventions.org/mediawiki/index.php/Files"))),
                Item("Ask...", ask ?? (() => Open("https://discourse.mcneel.com/"))),
                Item("Contribute...", (() => Open("https://github.com/PachydermAcoustic"))),
                Item("Donate...", (() => Open("https://www.orase.org/donate-1"))),
                Item("Contact...", (() => Open("mailto:info@orase.org"))),
            };
        }

        private static ButtonMenuItem Item(string text, Action action)
        {
            var item = new ButtonMenuItem { Text = text };
            item.Click += (_, _) => action();
            return item;
        }

        private static void Open(string target)
        {
            Process.Start(new ProcessStartInfo { FileName = target, UseShellExecute = true });
        }
    }
}
