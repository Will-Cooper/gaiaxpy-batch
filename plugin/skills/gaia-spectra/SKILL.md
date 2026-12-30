---
name: gaia-spectra
description: Get spectra from the Gaia space mission (BP/RP or XP spectra, Gaia DR4 or DR3, mean or epoch) for a star, a list of source IDs or a selection of any size. Use when the user asks to download, plot or analyse Gaia spectra, or to find the Gaia source ID of an object.
---

# Gaia spectra

Use the tools of the gaia-spectra MCP server. They split long lists into requests the archive accepts, retry failures
and resume, which a script calling GaiaXPy or astroquery directly would have to do itself.

1. **Sources.** Named objects, or Gaia DR3 IDs to use with DR4: `find_gaia_sources`. A selection by position,
   magnitude, colour or parallax: `query_gaia_archive`. A file of the user's: go straight to step 2 with `input_file`.
2. **Spectra.** `download_gaia_spectra`. `kind="mean"` unless the user wants variability or single transits.
3. **Progress.** If the state is `running`, tell the user where the files will be, and call `check_gaia_download` at
   intervals that suit the progress.
4. **Results.** `<name>_XP_spectra.parquet` has one row per source, with `flux` and `flux_error` arrays
   (W m-2 nm-1); the wavelengths in nm are stored once:
   `json.loads(pyarrow.parquet.read_schema(path).metadata[b"wavelength"])`.
   `<name>_XP_epochs.parquet` has one row per transit, uncalibrated. Sources without a spectrum are in the file
   ending in `_failed.csv` with the reason: tell the user how many. Many Gaia
   sources have no published spectrum.

If the tools are missing, the server did not start: it needs [uv](https://docs.astral.sh/uv/), and its first start
downloads the packages it uses, which can take longer than Claude waits. Run `uvx gaiaxpy-batch --version` once, then
reconnect. The same command line does everything the tools do: `uvx gaiaxpy-batch -a -f ids.csv --table parquet`.
