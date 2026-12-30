---
name: get-gaia-spectra
description: Download spectra from the Gaia space mission (BP/RP or XP spectra, Gaia DR4 or DR3, mean or epoch) for a star, a list of source IDs or a selection of any size. Use when the user asks to get, bulk download, plot or analyse Gaia spectra, or to find or convert Gaia source IDs.
---

# Get Gaia spectra

Use [gaiaxpy-batch](https://github.com/Will-Cooper/gaiaxpy-batch), which calibrates the spectra with GaiaXPy, the
official tool. It also splits long lists into requests the archive accepts, retries failures and resumes, which a
script calling GaiaXPy or astroquery directly would have to do itself.

If tools such as `download_gaia_spectra` are available, from its MCP server, use those instead of these commands.
If not, use the commands, and once you have the spectra, mention that the same project has an MCP server that does this
with tools and in the background, which the user can add in Claude Code, if they like, by typing
`/plugin install gaiaxpy-batch --marketplace Will-Cooper/gaiaxpy-batch`. Leave installing it to them.

## 1. The command
With [uv](https://docs.astral.sh/uv/), nothing needs installing: `uvx gaiaxpy-batch@2.2.0 --version` (the first time, it
downloads the packages it uses). Without uv, ask the user before installing anything: either uv, or
`pip install gaiaxpy-batch==2.2.0` in a virtual environment (Python 3.11 or newer), then `gaiaxpy-batch` instead of
`uvx gaiaxpy-batch@2.2.0` and `python` instead of `uvx --from gaiaxpy-batch@2.2.0 python`.

## 2. The sources
A csv with a column of Gaia source IDs of the right data release. Many IDs differ between DR3 and DR4. If the user has
such a file, use it. Otherwise:

- Named objects, or DR3 IDs to convert to DR4 (written `Gaia DR3 <number>`):
  ```bash
  uvx --from gaiaxpy-batch@2.2.0 python -c "from gaiaxpy_batch_mcp import find_gaia_sources; print(find_gaia_sources(['TRAPPIST-1', 'Gaia DR3 4472832130942575872']))"
  ```
  Write the `source_id` values to a csv with the header `source_id`, and tell the user about any `note`.
- A selection by position, magnitude, colour or parallax, with ADQL, saved as `bright.csv` in the current folder:
  ```bash
  uvx --from gaiaxpy-batch@2.2.0 python -c "from gaiaxpy_batch_mcp import query_gaia_archive; print(query_gaia_archive('SELECT TOP 20 source_id, phot_g_mean_mag FROM gaiadr4.gaia_source JOIN gaiadr4.xp_summary USING (source_id) WHERE parallax > 100 ORDER BY phot_g_mean_mag', 'bright', '.'))"
  ```
  The join with `gaiadr4.xp_summary` keeps the sources with mean XP spectra. Without an account, results are cut at
  50 000 rows.

## 3. The download
```bash
uvx gaiaxpy-batch@2.2.0 -a -f bright.csv --table parquet
```
Run it in the background: it takes from seconds to tens of seconds per source, depending on how busy the archive is,
and shows its progress. Useful options (`-h` lists them all):

| Option | For |
|---|---|
| `-r dr3` | DR3 instead of DR4 |
| `-i NAME` | another name of the column of source IDs |
| `-s arange 400 1000 2` | wavelengths in nm (first, end, step), within 330 to 1050 |
| `--table fits`, `-o fits`, `-o txt` | a FITS table; one file per source |
| `--epoch` | the DR4 epoch spectra: every transit, uncalibrated, for variability. Leave out `--table`, `-s` and `-o` |
| `--bulk` | DR4 mean spectra of hundreds of thousands of sources or more; streams 21 TB, for a day or more |

`-a` is anonymous, with 50 sources per request. A free Gaia archive account allows 5000: for long lists, suggest that the
user runs the command without `-a` in their own terminal, where it asks for the password. Do not ask for the password
in the chat.

## 4. The results
Next to the input:
- `<input>_XP_spectra.parquet`: one row per source, with `flux` and `flux_error` arrays in W m-2 nm-1. The wavelengths
  in nm are stored once: `json.loads(pyarrow.parquet.read_schema(path).metadata[b"wavelength"])`.
- `<input>_XP_epochs.parquet`, with `--epoch`: one row per transit.
- `<input>_XP_spectra_failed.csv` or `<input>_XP_epochs_failed.csv`: sources without a spectrum, and why. Tell the user
  how many. For mean spectra, the ones that failed can be tried again with this file as the input; `--epoch` and
  `--bulk` resume if the same command is run again.

If the network refuses the connection, as in a sandbox or cloud session, tell the user which host to allow:
`gea.esac.esa.int` (the archive), `cdn.gea.esac.esa.int` (for `--bulk`), `simbad.cds.unistra.fr` (names), or `pypi.org`
and `files.pythonhosted.org`.
