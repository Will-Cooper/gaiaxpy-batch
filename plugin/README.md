# Gaia spectra, a plugin for Claude Code
Lets Claude find Gaia sources and download their BP/RP (XP) spectra, from Gaia DR4 and DR3, for one source or millions.
For example, ask for "the Gaia spectra of TRAPPIST-1 and Barnard's star" or "the DR4 epoch spectra of the sources in
`my_sources.csv`". To install:
```
/plugin install gaiaxpy-batch --marketplace Will-Cooper/gaiaxpy-batch
```
It needs [uv](https://docs.astral.sh/uv/getting-started/installation/) and Python 3.11 or newer
(`uv python install 3.12` if you have none).

## What it runs
- An MCP server on your computer, from [gaiaxpy-batch](https://github.com/Will-Cooper/gaiaxpy-batch#ai-assistants-mcp-server).
  uv downloads that and the packages it uses from PyPI on the first start, in the exact versions of `uv.lock`, and
  installs them in the folder of the plugin.
- For each download of spectra, a process in the background, which carries on if Claude is closed.

## What it sends and saves
- To the ESA Gaia archive: source IDs and queries, and your archive username and password if you give them in the
  settings of the plugin. The password is kept in Claude Code's credential store. Both are optional.
- To SIMBAD: the names of the objects you ask for.
- The spectra, tables and logs are saved in the folder you choose (`~/gaia_spectra` by default). No other data are
  collected.
