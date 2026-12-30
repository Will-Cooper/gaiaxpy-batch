# gaiaxpy-batch: bulk download of Gaia spectra
<!-- mcp-name: io.github.Will-Cooper/gaiaxpy-batch -->
Download the Gaia DR4 (or DR3) BP/RP ("XP") spectra of a list of sources, however long, and save them as
csv tables and, if you like, one FITS or txt file per object. It can also download the DR4
[epoch spectra](#epoch-spectra---epoch), one per transit.
You give it a csv file of Gaia source IDs; it fetches the spectra from the
[Gaia archive](https://gea.esac.esa.int/archive/) and turns them into flux against wavelength with
[GaiaXPy](https://github.com/gaia-dpci/GaiaXPy), the official Gaia tool for XP spectra.

```bash
pip install gaiaxpy-batch
gaiaxpy-batch -a -f my_sources.csv --table parquet
```
or [ask an AI assistant](#ai-assistants-mcp-server), such as Claude, to do it for you.

Contents:
[Quick start](#quick-start) ·
[Your list of sources](#your-list-of-sources) ·
[Logging in](#logging-in) ·
[Examples](#examples) ·
[Epoch spectra](#epoch-spectra---epoch) ·
[What you get](#what-you-get) ·
[AI assistants](#ai-assistants-mcp-server) ·
[All the options](#all-the-options) ·
[Troubleshooting](#troubleshooting) ·
[How it works](#how-it-works-and-do-you-need-it) ·
[For developers](#for-developers) ·
[Citing](#citing)

## Quick start
These steps assume no Python set up at all; skip any you have done before.
Type the commands into a terminal (on Windows, the "Miniforge Prompt" installed in step 1).

1. **Install conda** (a manager for Python and its packages) with [Miniforge](https://github.com/conda-forge/miniforge).
   On Linux or macOS:
   ```bash
   curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
   bash Miniforge3-$(uname)-$(uname -m).sh
   ```
   (answer "yes" to the questions, then close and reopen the terminal).
   On Windows, download and run the `Miniforge3-Windows-x86_64.exe` installer from the
   [Miniforge page](https://github.com/conda-forge/miniforge).
2. **Download this repository**, with git:
   ```bash
   git clone https://github.com/Will-Cooper/gaiaxpy-batch.git
   cd gaiaxpy-batch
   ```
   or with the green "Code" button, "Download ZIP" on GitHub, then unzip it and `cd` into the folder.
3. **Create the environment** (a separate Python with exactly the package versions this was tested with;
   this takes a few minutes and is only needed once):
   ```bash
   conda env create -f environment.yml
   ```
4. **Activate it** (needed in every new terminal):
   ```bash
   conda activate gaiaxpy-batch
   ```
5. **Check it works**:
   ```bash
   gaiaxpy-batch --version
   ```
   which prints the versions, e.g. `gaiaxpy-batch 2.2.0 (GaiaXPy 3.0.0)`.
6. **Run the example**, five sources, without logging in:
   ```bash
   gaiaxpy-batch -a -f examples/example_ids.csv -n name -o fits
   ```
   This takes from a few seconds to a few minutes, depending on how busy the archive is, and ends with
   `5 of 5 sources have XP spectra` (with `-r dr3`, `4 of 5 sources have XP spectra, 1 no XP spectrum`).
   The spectra are in `examples/outputspectra/` (`example_1.fits`, ...) and in the csv files next to the input.
7. **Plot one**:
   ```bash
   python examples/plot_spectrum.py examples/outputspectra/example_1.fits examples/outputspectra/example_2.fits
   ```
   which saves `examples/outputspectra/example_1.png`.

To update later, run `git pull` (or download the ZIP again), then
`conda env update -f environment.yml --prune`.

Alternatively, without conda (Python 3.11 or newer), `pip install gaiaxpy-batch` in an environment of your own, or
with the exact versions this was tested with, from the downloaded repository:
```bash
python3 -m venv env            # creates a folder called env
source env/bin/activate        # on Windows: env\Scripts\activate
python -m pip install -r requirements.txt
python -m pip install --no-deps .
```

## Your list of sources
The input is a csv (comma separated values) file, or a VOTable (`.vot` or `.xml`, as the Gaia archive and TOPCAT
save them), with a column of Gaia source IDs, called `source_id` (or any name, given with `-i`), and any other
columns you like, which are kept in the outputs:
```csv
source_id,shortname
138877256416618112,alice
142522579844473600,bob
Gaia DR4 208760841091097472,charles
```
* Spectra come from Gaia DR4 by default; `-r dr3` gives the Gaia DR3 ones.
* The IDs can be plain numbers or `Gaia DR4 <number>` (`Gaia DR3 <number>` with `-r dr3`), as SIMBAD and VizieR
  write them. An ID named for the other release counts as invalid, as a source's ID can change between releases.
* Rows without a valid source ID are listed in the failed csv (see [What you get](#what-you-get)).
  If the IDs look like `1.38877E+17`, a spreadsheet has rounded them: they have lost digits and cannot be used.
  Make the column "text" in the spreadsheet, or keep the file as a csv.
* A column of names (`-n shortname`) names the per-object files; otherwise they are `GaiaDR4_<source_id>` (or `GaiaDR3_...`).

Where to get source IDs:
* **The Gaia archive**: [gea.esac.esa.int/archive](https://gea.esac.esa.int/archive/), "Search", "Advanced (ADQL)".
  [`examples/find_ids.adql`](https://github.com/Will-Cooper/gaiaxpy-batch/blob/main/examples/find_ids.adql) is an example query (the DR4 sources within 20 pc with XP spectra);
  download the result as csv.
* **SIMBAD**: the "Gaia DR4 ..." (or "Gaia DR3 ...") identifier of each object.
* **Cross-matches** of your own catalogue with `gaiadr4.gaia_source` (or `gaiadr3.gaia_source`).

Only some sources have XP spectra (in DR3, about 220 million, mostly brighter than G = 17.65 mag):
those in `gaiadr4.xp_summary` (or `gaiadr3.xp_summary`).
The others are listed as `no XP spectrum`, so checking first saves time on long lists.

## Logging in
Without logging in (`-a`), the archive allows only 50 source IDs per request.
Logged in, it allows 5000, so long lists download much faster
(see the archive's [user quotas](https://www.cosmos.esa.int/web/gaia-users/archive/collaborate#GaiaArchiveUserQuotas)).
Accounts are free: [register here](https://www.cosmos.esa.int/web/gaia-users/register).
The archive's other limits, which the defaults follow:

| Limit | Anonymous | Logged in |
|---|---|---|
| source IDs per request (`-c`) | 50 | 5000 |
| requests at the same time (`-w`) | 100, shared by all anonymous users | 5 |
| requests waiting in the queue | 50, shared by all anonymous users | 50 |

When the archive is busy (e.g. just after a data release) the shared anonymous limits fill up and requests are
refused with `HTTP 429`: log in.

Without `-a`, the script asks for your username and password.
To avoid typing the username (or to run it without a terminal, e.g. overnight with `nohup`), set it first:
```bash
export GAIA_USERNAME=your_username          # Linux, macOS
set GAIA_USERNAME=your_username             # Windows Command Prompt
$env:GAIA_USERNAME = "your_username"        # Windows PowerShell
```
`GAIA_PASSWORD` works the same way, but leaves the password in your shell history, so typing it when asked is safer.

## Examples
All of these are run from the `gaiaxpy-batch` folder, with the environment activated.

Calibrated spectra on the default wavelength grid, only as csv tables:
```bash
gaiaxpy-batch -f mysourceids.csv
```
One FITS file per object, named from the `shortname` column:
```bash
gaiaxpy-batch -f mysourceids.csv -n shortname -o fits
```
Your own wavelength grid (120 points from 600 to 1050 nm) with the smoother, truncated spectra, as txt files:
```bash
gaiaxpy-batch -f mysourceids.csv -s linspace 600 1050 120 -t -o txt
```
The uncalibrated (internally calibrated) BP spectrum, in electron/s:
```bash
gaiaxpy-batch -f mysourceids.csv -u -x BP -o fits
```
A long list, logged in, with details of every request:
```bash
export GAIA_USERNAME=your_username
gaiaxpy-batch -f my100000sources.csv -o fits -v
```
Trying again the sources that failed last time (the failed csv can be the input; see [Troubleshooting](#troubleshooting)):
```bash
gaiaxpy-batch -f mysourceids_XP_spectra_failed.csv -o fits
```
From Python (e.g. a Jupyter notebook) instead of the command line, with the same options as keywords:
```python
import numpy as np
from gaiaxpy_batch import batch

df = batch('mysourceids.csv', sampling=np.linspace(600, 1050, 120), outputstyle='fits', anonymous=True)
# df is your table with flux and flux_error arrays added
```

## Long lists: the bulk files (`--bulk`)
The archive also publishes the DR4 XP spectra as
[bulk files](https://cdn.gea.esac.esa.int/?prefix=Gaia/gdr4/Spectroscopy/XpContinuousMeanSpectrum/data/):
139 567 parquet files of about 13 000 sources each (21 TB in all), in order of source ID.
With `--bulk`, the script reads the spectra from these instead of asking the archive for them:
```bash
gaiaxpy-batch -f mysourceids.vot --bulk -s linspace 600 1050 120
```
* It reads the end of each file first (a few kB) and skips the files without any of your sources.
  The others are downloaded into memory (about 150 MB per worker, `-w`), your rows are kept, and the rest is
  discarded: **nothing from the bulk files is saved to disk**.
* The spectra are the same as those the archive gives (checked: identical fluxes, errors equal to 1 part in 10<sup>7</sup>).
* No login is needed; `-c` does not apply.
* **When to use it.** Sources with XP spectra are spread evenly through the files, so a list of more than about
  100 000 sources needs most of the 21 TB to be streamed. At 50 MB/s per worker that is a day or more with
  four workers. Use it when the archive is too slow or refuses requests (as just after a data release), or for
  lists of hundreds of thousands to millions of sources; otherwise the archive is quicker.
* **It resumes.** The results of each bulk file are kept in `mysourceids_XP_bulk/` next to the input, so if it
  stops (Ctrl-C, a lost connection), running the same command again carries on where it was. A file that failed
  every retry is tried again. The folder is deleted once everything is saved. Changing `-s`, `-t`, `-u` or `-x`
  in between is refused, as the spectra would not match: use the same options, or delete the folder to start again.
* Only Gaia DR4 (`-r dr4`, the default) has these files.

## Epoch spectra (`--epoch`)
Gaia observed each source many times, and DR4 has the BP and RP spectrum of every transit (about 90 per source).
`--epoch` downloads these instead of the mean spectra:
```bash
gaiaxpy-batch -f mysourceids.csv --epoch
```
* **One table**, `mysourceids_XP_epochs.parquet`, with **one row per transit**, sorted by time within each source.
  It has every column of the archive under the archive's names, among them `source_id`, `transit_id`, and for each
  of `bp_` and `rp_`: `obs_time`, `pseudo_wavelength`, `flux` and `flux_error` (arrays of 60 samples),
  `masked_samples`, `gate` and the CCD flags. The units and descriptions are in the parquet metadata.
* **They are as the archive has them**: internal fluxes (electron/s) against pseudo-wavelength, not calibrated and
  not resampled. That is enough to compare the transits of one source with each other. To go further,
  `gaiaxpy.load_epoch_spectra('mysourceids_XP_epochs.parquet')` reads the table into GaiaXPy, whose epoch
  calibration also needs an instrument calibration file.
* Samples that DR4 masked are kept, and `masked_samples` has their positions (counting from 0).
  A transit without a BP or RP spectrum has empty arrays and no time for it.
* **It is slow**: the archive took about 25 s per source in December 2026, so about 8 sources a minute with the default
  four workers. Requests are small (5 sources, `-c`) because the archive drops long ones. There are no bulk files of
  epoch spectra.
* **It resumes.** Each finished request is saved as it arrives (in `mysourceids_XP_epochs_parts/` until the run ends),
  and sources already in the table are not downloaded again, so running the same command again only asks for the rest,
  also after adding sources to your list. Sources you remove from the list stay in the table. To download everything
  again, delete the table.
* Sources without epoch spectra, or that failed, are listed in `mysourceids_XP_epochs_failed.csv` with the reason.
  If some fail every time, try `-c 1`: one bad source fails its whole request.
* Only the options for the input, login and requests apply (`-f`, `-i`, `-a`, `-c`, `-w`, `--retries`,
  `--retry-delay`, `--timeout`, `-v`); others, such as `-s` or `-o`, are refused.

For example, the RP spectra of one source against wavelength, without the masked samples:
```python
import numpy as np
import pandas as pd
from gaiaxpy import pwl_range, pwl_to_wl

epochs = pd.read_parquet('mysourceids_XP_epochs.parquet')
low, high = sorted(pwl_range('RP', 'dr4'))  # the samples at the ends are outside the band
for _, transit in epochs[epochs.source_id == 6727514073835183872].iterrows():
    good = (transit.rp_pseudo_wavelength >= low) & (transit.rp_pseudo_wavelength <= high)
    good[transit.rp_masked_samples] = False
    wave = pwl_to_wl('RP', transit.rp_pseudo_wavelength[good], 'dr4')  # nm
    flux, error = transit.rp_flux[good], transit.rp_flux_error[good]
```

## What you get
For an input `mysourceids.csv` (or `.vot`), next to it:

| File | Contents |
|---|---|
| `mysourceids_XP_spectra.csv` | your table, with `flux` and `flux_error` columns added (empty where there is no spectrum) |
| `mysourceids_XP_spectra_cut.csv` | the same, only the rows with spectra |
| `mysourceids_XP_spectra_failed.csv` | the sources without spectra, and why (only if there are any) |
| `outputspectra/<name>.fits` or `.txt` | with `-o`: wavelength, flux and flux error, one file per object |

* `outputspectra/` is created if it does not exist. Files in it with the same names are overwritten.
* **Disk space.** Before downloading, the script prints how much space the outputs will take, and stops if there is
  not enough. As a guide, per source: about 3.8 kB in each csv at 120 wavelengths (`-s linspace 600 1050 120`)
  or 22 kB at the default 685, plus about 11 kB (120) or 25 kB (685) per FITS file. For 1.7 million sources at
  120 wavelengths that is about 13 GB of csvs and 19 GB of FITS files, or about 1.6 GB with `--table`.
* **Wavelengths** are in nm. By default, calibrated spectra are sampled from 336 to 1020 nm in 2 nm (DR3) or
  1 nm (DR4) steps (GaiaXPy's default), and uncalibrated ones at GaiaXPy's pseudo-wavelengths 0 to 60, kept within
  the band's range (about 330-643 nm for BP and 635-1020 nm for RP) and converted to nm.
* **Fluxes** are in W m<sup>-2</sup> nm<sup>-1</sup> (calibrated) or electron s<sup>-1</sup> (uncalibrated, `-u`).
  `electron/s` is not a standard FITS unit, so astropy warns when you read it.
* **Partial spectra:** a calibrated spectrum is NaN (not a number) where a band is missing, e.g. below about 640 nm
  (roughly 44 per cent of the default grid) for a source with only an RP spectrum, which is common for very red
  sources such as ultracool dwarfs. These still count as successes; the script warns how many there are.
  **Check for NaNs before integrating or fitting a spectrum** (e.g. `numpy.isfinite(flux)`), or functions such as
  `numpy.trapezoid` will return NaN.
* The wiggles in XP spectra are real: they come from the functions the spectra are made of. They are strongest in
  faint sources and at the blue end. Truncation (`-t`) smooths them.
* The FITS files have the header keywords `SOURCEID`, `OBJECT`, `XPMODE` (calibrate, or convert BP/RP) and
  `GAIAXPY` (its version). The txt files have a one line header.
* The csv `flux` and `flux_error` columns are arrays written as text; to read them back:
  ```python
  import pandas as pd
  from gaiaxpy_batch import str2float
  df = pd.read_csv('mysourceids_XP_spectra_cut.csv')
  flux = str2float(df.flux[0])
  ```

The `reason` column of the failed csv is one of:

| Reason | Meaning | What to do |
|---|---|---|
| `no XP spectrum` | the release has no XP spectrum for this source | nothing, most faint sources have none |
| `no BP spectrum` / `no RP spectrum` | with `-u`, the source has only the other band | try the other band (`-x`), or calibrated spectra |
| `invalid source ID` | the row has no usable source ID | correct the input |
| `calibration failed` | GaiaXPy could not use the downloaded spectrum | rare, check the source in the archive |
| `download failed` | the archive failed every retry | try again later with the failed csv as input (with `--bulk`: the same command, which resumes) |
| `not attempted` | the script stopped (the archive seemed down, or Ctrl-C) | try again later with the failed csv as input |

### When some sources fail
A failure never loses more than it has to:
* Sources without an XP spectrum are simply missing from the archive's answer; only they are listed as
  `no XP spectrum`, the rest of the request is kept.
* If GaiaXPy cannot calibrate some of the spectra of a request (say 5 of 5000), the downloaded spectra are split
  in halves and calibrated again, without downloading them again, until only those 5 are left as
  `calibration failed`.
* If the archive rejects a request as bad (HTTP 4xx), it is split in halves and sent again, down to the source
  that caused it. If it says the request has too many source IDs, all requests are made that size.
* Only when the archive fails a whole request on every retry (HTTP 5xx, time-outs, dropped connections) are all
  its sources listed as `download failed`. With `--bulk`, the same applies to a whole bulk file: running the same
  command again tries it again.

### One table of all the spectra (`--table`)
For long lists, `--table parquet` or `--table fits` saves the sources with spectra as one table,
`mysourceids_XP_spectra.parquet` or `.fits`, **instead of** the full and cut csvs (the failed csv is still written):
one row per source, with your columns and `flux` and `flux_error` as array columns, and the wavelengths stored once.
* It is about eight times smaller than the two csvs: for 1.7 million sources at 120 wavelengths, about 1.6 GB
  instead of 13 GB, and it loads in seconds.
* `flux` and `flux_error` are float32, which keeps about 7 significant digits: far finer than the spectra's own
  uncertainties (about 1 per cent), so nothing is lost. (float16 cannot hold fluxes as small as 10<sup>-17</sup>.)
  Source IDs stay 64 bit integers, as they have up to 19 digits.
* The FITS table is a single `SPECTRA` extension (not one extension per object, which would be far slower), with
  the wavelengths in a `WAVELENGTH` extension; the parquet table keeps the wavelengths in its metadata.
  Both also record the release, the GaiaXPy version and the flux unit. TOPCAT opens both.

```python
import json
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
df = pd.read_parquet('mysourceids_XP_spectra.parquet')
wave = np.array(json.loads(pq.read_schema('mysourceids_XP_spectra.parquet').metadata[b'wavelength']))
flux = np.vstack(df.flux.to_numpy())  # one row per source

from astropy.io import fits
with fits.open('mysourceids_XP_spectra.fits') as hdus:
    wave = hdus['WAVELENGTH'].data
    spectra = hdus['SPECTRA'].data  # spectra['source_id'], spectra['flux'][i], ...
```

#### Unpacking a table into one file per source (`gaiaxpy-unpack`)
If you want separate files after all, `gaiaxpy-unpack` turns a table into one FITS (or txt) file per source, in
`outputspectra/` next to the table. The files are the same as those `gaiaxpy-batch -o fits` writes (to float32
precision), so you can keep only the small table and unpack the sources you need later, or all of them:
```bash
gaiaxpy-unpack -f mysourceids_XP_spectra.parquet              # GaiaDR4_<source_id>.fits
gaiaxpy-unpack -f mysourceids_XP_spectra.fits -n name -o txt    # <name>.txt, from your name column
```
It reads the release, the flux unit and the calibration mode from the table, and like `gaiaxpy-batch` it checks
there is space on the disk first (about 11 kB per source at 120 wavelengths, 25 kB at 685).

Loading a FITS spectrum in Python:
```python
from astropy.table import Table
t = Table.read('examples/outputspectra/example_1.fits')
print(t['wave'], t['flux'], t['fluxerror'], t.meta['SOURCEID'])
```

## AI assistants (MCP server)
`gaiaxpy-batch mcp` is an [MCP](https://modelcontextprotocol.io) server: it gives an AI assistant tools to find Gaia
sources and download their spectra, so that you can ask for "the Gaia spectra of TRAPPIST-1 and Barnard's star" or
"the DR4 epoch spectra of the sources in `my_sources.csv`". It runs on your computer and saves the files there
(in `~/gaia_spectra` unless you say otherwise), so it works in assistants that run there too, not on a website.

With [uv](https://docs.astral.sh/uv/getting-started/installation/) installed, download it once, so that
the assistant does not wait for it the first time:
```bash
uvx gaiaxpy-batch --version
```
then, in **Claude Code**, install the plugin:
```
/plugin install gaiaxpy-batch --marketplace Will-Cooper/gaiaxpy-batch
```
or add only the server, from a terminal: `claude mcp add --scope user gaia-spectra -- uvx gaiaxpy-batch mcp`.
In **Claude Desktop** and most other assistants, add this to the MCP configuration file:
```json
{"mcpServers": {"gaia-spectra": {"command": "uvx", "args": ["gaiaxpy-batch", "mcp"]}}}
```
Without uv, give the full path of an installed `gaiaxpy-batch` as the command, and `mcp` as its only argument.

| Tool | What it does |
|---|---|
| `find_gaia_sources` | source IDs of named objects (from SIMBAD), and the DR4 IDs of DR3 IDs |
| `query_gaia_archive` | runs an ADQL query and saves the result as a csv (at most 50 000 rows without logging in) |
| `download_gaia_spectra` | starts a download of mean or epoch spectra, in the background |
| `check_gaia_download` | the progress of a download, and its files |
| `stop_gaia_download` | stops a download, keeping what it has |

Downloads carry on if you close the assistant. Next to its spectra each has a `<name>_download.log`, with what
`gaiaxpy-batch` printed, and a `<name>_download.json`, with the options it ran with.
The server uses the archive anonymously unless `GAIA_USERNAME` and `GAIA_PASSWORD` are both set in its environment
(see [Logging in](#logging-in)), which the plugin has settings for; do not type your password to the assistant.

## All the options
```
gaiaxpy-batch -f FILE [options]
```
| Option | What it does |
|---|---|
| `-f FILE`, `--filename` | the input csv (the only one you must give) |
| `-r dr3` or `-r dr4`, `--release` | the Gaia data release of the spectra (default `dr4`) |
| `-i NAME`, `--idcolname` | the column with the source IDs (default `source_id`) |
| `-n NAME`, `--namecol` | the column with names for the per-object files (default `GaiaDR4_<source_id>` or `GaiaDR3_<source_id>`) |
| `-o fits` or `-o txt`, `--outputstyle` | also write one file per object, in `outputspectra/` |
| `--table parquet` or `--table fits` | write the spectra as one table instead of the full and cut csvs (see [One table](#one-table-of-all-the-spectra---table)) |
| `-s FUNCTION START END STEP`, `--sampling` | the wavelength grid in nm: `linspace 600 1050 120` (120 points), `arange 400 1000 2` (every 2 nm) or `geomspace ...`; 330 to 1050 nm |
| `-t`, `--truncate` | use only the basis functions GaiaXPy recommends: smoother, less noisy spectra |
| `-u`, `--uncalibrated` | the uncalibrated BP or RP spectrum (`gaiaxpy.convert`) instead of the calibrated one (`gaiaxpy.calibrate`) |
| `-x BP` or `-x RP`, `--xp` | with `-u`, which band (default RP) |
| `--bulk` | read the spectra from the DR4 bulk files instead (see [Long lists](#long-lists-the-bulk-files---bulk)) |
| `--epoch` | the DR4 epoch spectra, one row per transit (see [Epoch spectra](#epoch-spectra---epoch)) |
| `-a`, `--anonymous` | do not log in (50 sources per request) |
| `-c N`, `--chunksize` | source IDs per request (default 50 anonymous, 1000 logged in, 5 with `--epoch`; the archive allows up to 50 and 5000) |
| `-w N`, `--workers` | requests at the same time (default 4, at most 5 logged in) |
| `--retries N` | how often to retry a request the archive failed (default 3) |
| `--retry-delay S` | seconds before the first retry, doubled each time (default 30, so 30, 60, 120) |
| `--timeout S` | seconds without an answer before a request is given up (default 900) |
| `-v`, `--verbose` | print details of every request, login and failure |
| `--version`, `-h` | the version, or this list |

The exit status is 0 if everything worked (or has no XP spectrum), 1 if some sources could not be downloaded,
and 2 if nothing could be downloaded or the input is wrong, for use in scripts.

## Troubleshooting
* **It sits at 0 per cent for a long time.** The progress bar moves when a whole request finishes, and the archive
  can take many minutes per request when it is busy. Use `-v` to see the logins and requests.
* **`Error 500`, `Error 503`, `Could not open JPA EntityManager`, `File is not a zip file`.**
  The archive is struggling. These are retried automatically (after 30, 60 and 120 s);
  if three requests in a row fail every retry, the script stops, saves what it has, and lists the rest as
  `not attempted`. Try again later with the failed csv as the input. The website
  ([gea.esac.esa.int/archive](https://gea.esac.esa.int/archive/)) shows whether the archive is up.
* **`RemoteDisconnected: Remote end closed connection without response`, `HTTP 429`, or minutes per source.**
  The archive is overloaded, as on the day of a data release. Log in (anonymous users share one queue), try again
  later, or use `--bulk`.
* **`HTTP Status 401 - Unauthorized: Credentials expiration`.** The archive ends logins after about 30 minutes;
  the script logs in again by itself. No need to do anything.
* **`Could not log in to the Gaia archive`.** Either the username or password is wrong (check them on the archive
  website), or the archive is down.
* **Stopping it.** Ctrl-C stops new requests, waits for those in progress, and saves what has finished;
  a second Ctrl-C, more than a second later, quits straight away without saving.
* **`Column 'source_id' not found`.** Give the name of your source ID column with `-i`.
* **`conda: command not found`.** Close and reopen the terminal after installing Miniforge, or on Windows use the
  "Miniforge Prompt".
* **`gaiaxpy-batch: command not found`.** Activate the environment first: `conda activate gaiaxpy-batch`
  (or run `python gaiaxpy_batch.py ...` from this folder).

## How it works, and do you need it?
GaiaXPy itself accepts a list of source IDs, but sends them all to the archive in one request, logging in each time,
so it cannot fetch more than 50 sources at once anonymously (5000 logged in), and one failure loses the whole list.
For a handful of sources, GaiaXPy alone is just as good:
```python
from gaiaxpy import calibrate
df, sampling = calibrate([138877256416618112, 142522579844473600], save_file=False)
```
This script downloads the XP spectra (as the coefficients of basis functions) itself with `astroquery`,
exactly as GaiaXPy does, in parallel requests within the archive's limits, with the retries described in
[Troubleshooting](#troubleshooting), and hands them to GaiaXPy to calibrate or convert, so the spectra are GaiaXPy's own.

For hundreds of thousands of sources or more, `--bulk` reads the archive's bulk XP files instead
(see [Long lists](#long-lists-the-bulk-files---bulk)).

More about the GaiaXPy functions used:
[calibrate tutorial](https://gaia-dpci.github.io/GaiaXPy-website/tutorials/Calibrator%20tutorial.html),
[convert tutorial](https://gaia-dpci.github.io/GaiaXPy-website/tutorials/Converter%20tutorial.html).

**Gaia DR4**: the mean XP spectra are downloaded and calibrated as GaiaXPy 3 does; the epoch spectra (`--epoch`) are
saved as the archive has them. `-r dr3` gives the DR3 spectra.

## For developers
* `requirements.txt` has the exact versions tested (`requirements-dev.txt` adds the test tools), and
  `environment.yml` installs them; `pyproject.toml` has the looser ranges used by `pip install .`.
  To regenerate the pins, in a fresh Python 3.12 environment run `python -m pip install . && python -m pip freeze --exclude-editable`
  and drop gaiaxpy-batch, pip, setuptools and wheel.
  If your conda adds packages to every new environment (`conda config --show create_default_packages`),
  `conda env create` adds them here too; the pinned versions are still the ones installed.
* Tests (the archive and GaiaXPy are mocked, except for the network test):
  ```bash
  python -m pytest --cov=gaiaxpy_batch       # offline
  python -m pytest -m network                # queries the Gaia archive
  ruff check .
  ```
* GitHub Actions runs the tests on the pinned versions and on the newest allowed versions (Python 3.11 to 3.14,
  Linux, macOS and Windows), weekly as well as on every pull request.
* Changes are listed in [CHANGELOG.md](https://github.com/Will-Cooper/gaiaxpy-batch/blob/main/CHANGELOG.md).

After a release, move the Claude Code plugin to it, once it is on PyPI: put the version in `plugin/pyproject.toml`
(twice) and `plugin/.claude-plugin/plugin.json`, and run `uv lock --no-config --upgrade` in `plugin/`.

## Citing
Please cite GaiaXPy following the instructions on its
[documentation page](https://gaiaxpy.readthedocs.io/en/latest/cite.html); this version was tested with GaiaXPy 3.0.0.

If you use the software from this repository, please cite the latest version through this Zenodo badge:
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.6627325.svg)](https://doi.org/10.5281/zenodo.6627325)
