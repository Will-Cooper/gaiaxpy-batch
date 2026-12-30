# Gaia spectra, a skill for Claude
Teaches Claude to download spectra from the Gaia space mission: the BP/RP (XP) spectra of Gaia DR4 and DR3, mean or
epoch, for one star or a list of any length. For example, ask for "the Gaia spectra of TRAPPIST-1 and Barnard's star",
or "the DR4 epoch spectra of the sources in `my_sources.csv`".

Claude runs [gaiaxpy-batch](https://github.com/Will-Cooper/gaiaxpy-batch), an open source command line tool, which
calibrates the spectra with GaiaXPy, splits long lists into requests the Gaia archive accepts, retries failures and
resumes.

## What it needs
Claude must be able to run commands. It uses [uv](https://docs.astral.sh/uv/getting-started/installation/) if you have
it, or asks you before installing gaiaxpy-batch with pip.

The same project has an [MCP server](https://github.com/Will-Cooper/gaiaxpy-batch#ai-assistants-mcp-server), a separate
plugin that is not needed for this one. Claude mentions it, and uses its tools if you have installed it.

## What it runs, sends and saves
The plugin is only written instructions: it has no code of its own, hooks or servers. Following them, Claude
- downloads gaiaxpy-batch, and the packages it uses, from PyPI;
- sends source IDs and queries to the ESA Gaia archive, and the names of the objects you ask for to SIMBAD;
- saves the spectra on the computer it runs on, next to the list of sources.

The author collects no data. An archive account is optional, and Claude is told not to ask for its password.
