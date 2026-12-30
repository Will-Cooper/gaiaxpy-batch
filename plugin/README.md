# Gaia spectra, a plugin for Claude Code
Lets Claude find Gaia sources and download their BP/RP (XP) spectra, by running the MCP server of
[gaiaxpy-batch](https://github.com/Will-Cooper/gaiaxpy-batch#ai-assistants-mcp-server) on your computer.
It needs [uv](https://docs.astral.sh/uv/getting-started/installation/), which downloads gaiaxpy-batch from PyPI. To install:
```
/plugin install gaiaxpy-batch --marketplace Will-Cooper/gaiaxpy-batch
```

It connects to the ESA Gaia archive and to SIMBAD, sends them only the source IDs, names and queries needed, and
writes to the folder you choose (`~/gaia_spectra` by default). It collects no data.
