# Changelog

## Unreleased

### Added
- `skill-plugin/`: a plugin with only a skill, for Claude's plugin directory, which tells Claude to use the
  `gaiaxpy-batch` command.

## 2.2.0 (2026-12-30)

### Added
- `gaiaxpy-batch mcp`: an MCP server, with which AI assistants such as Claude can find Gaia sources by name, convert
  DR3 source IDs to DR4, query the archive, and download spectra in the background. Also as a Claude Code plugin.
- Releases are published on PyPI (`pip install gaiaxpy-batch`) and in the MCP registry.

### Changed
- The archive's notices are printed to stderr instead of stdout.

## 2.1.0 (2026-12-30)
For GaiaXPy 3.0.0 and Gaia DR4.

### Added
- `--epoch`: downloads the DR4 epoch XP spectra to one parquet table, one row per transit, with the archive's columns
  as they are (not calibrated). Each finished request is kept, so that running the same command again resumes.
- `--bulk`: reads the DR4 spectra from the archive's bulk parquet files (139 567 files, 21 TB) instead of asking
  the archive, for long lists or when the archive is overloaded. Files without any of the sources are skipped from
  their footers, the others are streamed through memory (nothing from them is saved to disk), and the results of
  each file are kept in `<input>_XP_bulk/` so that running the same command again resumes.
- VOTable input (`.vot`, `.xml`) as well as csv.
- `gaiaxpy-unpack`: turns a `--table` file into one FITS or txt file per source, the same as `-o` writes.
- `--table parquet|fits`: the sources with spectra as one table (float32 flux and flux error array columns, the
  wavelengths stored once) instead of the full and cut csvs; about eight times smaller.
- Before downloading, the size of the outputs is estimated and printed, and the run stops if the disk does not
  have room for them.
- `-r`/`--release dr3|dr4`: the Gaia data release of the spectra (default `dr4`, which is
  **breaking**: `-r dr3` gives the DR3 spectra of earlier versions). DR4 mean spectra are downloaded
  as GaiaXPy 3 does (`MEAN_SPECTRUM_XP`), and calibrated or converted with the DR4 models.
- The FITS files have a `RELEASE` header keyword; default object names are `GaiaDR4_<id>` or `GaiaDR3_<id>`.
- `examples/find_ids.adql` queries DR4 (`gaiadr4.xp_summary`).

### Fixed
- Two interrupts in quick succession (e.g. from `timeout -s INT`) could hang the script or lose what had finished.

### Changed
- `pyarrow` is a direct dependency (it already came with GaiaXPy 3).
- When no source has a spectrum, the error counts every source, not only those with a recorded reason.
- Needs GaiaXPy 3 (`gaiaxpy>=3,<4`): 2.2.0 removed `gaiaxpy.core.server.data_release`, which this script imported.
  The archive server and retrieval types are now set here, not imported from GaiaXPy's internals.
- **Breaking** for DR3 users too: uncalibrated (`-u`) spectra by default keep only the points of GaiaXPy's 0-60
  pseudo-wavelength grid inside the band's range (GaiaXPy 3 no longer extrapolates the dispersion relation), and a `-u` sampling outside the
  dispersion relation is an error.
- IDs named for the other release (e.g. `Gaia DR3 123` without `-r dr3`) are invalid source IDs.
- Dropped the `pandas<4` cap (GaiaXPy 3 no longer sets the pandas option it guarded against).
- Pins refreshed in a fresh Python 3.12 environment (astropy 8.0.3, astroquery 0.4.12, charset-normalizer 3.5.3,
  PyYAML 6.0.4, soupsieve 4.1.4, ...), and `actions/checkout` v7 in every workflow.

## 2.0.2 (2026-11-13)
### Fixed
- `--version` reported 2.0.0 on the 2.0.1 release: the version now has one source, `gaiaxpy_batch.__version__`.
- `-c`/`-w` below 1, negative `--retries`/`--retry-delay` and a `--timeout` of 0 or less are errors, rather than
  silently changed.

### Changed
- Shorter docstrings and README "How it works"; simpler argument parsing and `str2float`.
- stdout is hidden only while downloading, so the credential prompt no longer needs checking twice.

## 2.0.1 (2026-10-23)
For GaiaXPy 2.1.5 and the Gaia archive's October 2026 request limits. Needs Python 3.11 or newer.

### Changed
- Downloads the XP continuous spectra with astroquery, in requests of at most 50 source IDs anonymously or
  1000 logged in (the archive allows 50 and 5000), several at once (`-w`), each worker logging in once,
  and hands them to GaiaXPy to calibrate or convert. GaiaXPy alone sends a whole list in one request.
- Retries requests the archive fails (HTTP 5xx, broken responses, time-outs) with increasing waits
  (`--retries`, `--retry-delay`, `--timeout`), logs in again when the archive ends a login, and stops if the
  archive seems to be down, saving what it has.
- Ctrl-C saves what has finished; a second Ctrl-C quits at once.
- The failed csv lists every source without a spectrum with a reason, and can be used as the input to try again.
  Exit status 1 if some sources could not be downloaded, 2 if none could or the input is wrong.
- Checks the input csv and options before asking for a password or downloading anything.
- Source IDs are read exactly (a blank cell no longer corrupts 19-digit IDs), and `Gaia DR3 <id>` names work.
- `-x` defaults to unset (RP), so giving it without `-u` can be warned about.
- Packaged with `pyproject.toml`, with a `gaiaxpy-batch` command; `python gaiaxpy_batch.py` still works.
  `utils.py` and `TabulatedDispersionFunction.csv` are gone (GaiaXPy has the same dispersion function).
- `requirements.txt` and `environment.yml` install the exact versions tested.

### Fixed
- The wavelength grid of saved spectra is the one GaiaXPy used (the default grid is 336 to 1020 nm,
  not the 336 to 1200 nm previously written).
- Uncalibrated mode without `-s`, and uncalibrated BP spectra no longer fail.
- Saving without `-n`, with blank, shared or unsafe names, no longer fails or overwrites files.
- Arrays of more than 1000 points are written to the csv in full.
- Output names for paths containing `.csv`, and `.CSV` inputs.
- The flux unit of uncalibrated fits files (`electron/s`) is kept.
- The sampling (`-s`) is no longer passed to `exec`.
- astroquery's temporary files no longer end up in the working directory.

## 1.2.0 (2022-06-16)
The last release for GaiaXPy 1.1.1 and Python 3.9.
