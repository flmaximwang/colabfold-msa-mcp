# colabfold-msa-mcp

A standalone MCP (Model Context Protocol) server and CLI for generating and
inspecting ColabFold MSAs through the public ColabFold MMseqs2 API
(`https://api.colabfold.com`). It contains the ColabFold MSA core library
extracted from BioRazer (HTTP transport, ticket lifecycle, FASTA/A3M parsing,
paired/unpaired result layout, template handling, and visualization) with no
dependency on BioRazer itself.

The package provides:

- **`colabfold-msa-mcp`** — a FastMCP server exposing ColabFold MSA tools to
  agents (stdio or HTTP transports).
- **`colabfold-msa`** — a standalone drop-in CLI for running the same search
  pipeline from a terminal.
- **`colabfold_msa_mcp`** — the underlying Python library.

## Installation

Requires Python 3.11 or newer. [uv](https://docs.astral.sh/uv/) is recommended.

### Install as a uv tool (recommended)

`uv tool install` installs both `colabfold-msa-mcp` and `colabfold-msa`
globally into `~/.local/bin` (make sure `~/.local/bin` is on your `PATH`):

```bash
uv tool install git+https://github.com/flmaximwang/colabfold-msa-mcp
```

Update to the latest revision later with:

```bash
uv tool upgrade colabfold-msa-mcp
# or force a reinstall from GitHub:
uv tool install --reinstall git+https://github.com/flmaximwang/colabfold-msa-mcp
```

For local development, install your checkout in editable mode:

```bash
uv tool install -e /path/to/colabfold-msa-mcp
```

### From a local checkout (development)

```bash
git clone https://github.com/flmaximwang/colabfold-msa-mcp
cd colabfold-msa-mcp
uv sync
```

### Run directly with `uvx`

```bash
uvx --from git+https://github.com/flmaximwang/colabfold-msa-mcp colabfold-msa-mcp
```

Or run the CLI with `uvx`:

```bash
uvx --from git+https://github.com/flmaximwang/colabfold-msa-mcp colabfold-msa -i "MTSENLYFQG" -o ./msa_out
```

### With pip

```bash
pip install git+https://github.com/flmaximwang/colabfold-msa-mcp
# or, if published to PyPI:
pip install colabfold-msa-mcp
```

Matplotlib runs headlessly (`Agg` backend). No display server is required.

## MCP Client Configuration

### Installed uv tool (recommended)

After installing with `uv tool install`:

```json
{
  "mcpServers": {
    "colabfold-msa": {
      "command": "colabfold-msa-mcp"
    }
  }
}
```

GUI clients that do not load `~/.local/bin` onto `PATH` can use the full path
to the executable instead:

```json
{
  "mcpServers": {
    "colabfold-msa": {
      "command": "~/.local/bin/colabfold-msa-mcp"
    }
  }
}
```

### stdio via a local checkout with `uv`

```json
{
  "mcpServers": {
    "colabfold-msa": {
      "command": "uv",
      "args": [
        "--directory",
        "/absolute/path/to/colabfold-msa-mcp",
        "run",
        "colabfold-msa-mcp"
      ]
    }
  }
}
```

### stdio via `uvx` from GitHub

```json
{
  "mcpServers": {
    "colabfold-msa": {
      "command": "uvx",
      "args": [
        "--from",
        "git+https://github.com/flmaximwang/colabfold-msa-mcp",
        "colabfold-msa-mcp"
      ]
    }
  }
}
```

### HTTP transports

The server also supports SSE and Streamable HTTP for clients that prefer a
network transport:

```bash
colabfold-msa-mcp --transport streamable-http --host 127.0.0.1 --port 8000
colabfold-msa-mcp --transport sse --host 127.0.0.1 --port 8000
```

The default transport is `stdio`. When using stdio, `stdout` is reserved for
JSON-RPC messages; all diagnostics go to `stderr`.

## MCP Tools

All tools return JSON-serializable dictionaries. Network, disk, and plotting
work is executed off the asyncio event loop so long searches do not block the
server. Input errors are reported as clean errors/validation results — the
server never calls `sys.exit()`.

### `search_msa`

Parse one or more sequences, validate them, run a full blocking MSA (+ optional
template) search, and return paths plus A3M summaries.

Parameters:

- `sequences: str` — FASTA text, a raw sequence, a `:`-separated multi-chain
  complex, or a path to a FASTA file.
- `output_dir: str` — root output directory.
- `pair_mode: Literal["unpaired", "paired", "paired+unpaired"] = "unpaired"`.
- `use_env: bool = True` — include the environmental database (`bfd`/`mgnify`).
- `use_filter: bool = True` — apply MSA filtering.
- `pair_strategy: Literal["greedy", "complete"] = "greedy"`.
- `fetch_templates: bool = True` — fetch and split template CIF structures.
- `local_rcsb_database: str | None = None` — optional local RCSB mirror root.
- `generate_plots: bool = True` — generate sequence logo and coverage plots.
- `host: str = "https://api.colabfold.com"` — MMseqs2 API base URL.

Returns: `output_dir`, `pair_mode`, `per_seq` (mapping sequence name to
`files`, `plots`, `m8_files`, `template_files`, `report`, and `a3m_summaries`),
and `templates`.

### `submit_msa_ticket`

Non-blocking submission for **one** sequence record (a single chain or a
`:`-separated multi-chain complex, or a one-record FASTA). Multiple records in
the input are rejected — use `:` to separate chains of a complex instead.

Parameters:

- `sequence: str` — one record as described above.
- `mode_kind: Literal["unpaired", "paired"] = "unpaired"`.
- `use_env: bool = True`.
- `use_filter: bool = True`.
- `pair_strategy: Literal["greedy", "complete"] = "greedy"`.
- `start_index: int = 101` — starting numeric chain ID (`>101`, `>102`, ...).
- `host: str = "https://api.colabfold.com"`.

Returns: `ticket_id`, `status`, `name`, `chains`, `chain_ids`, `endpoint`,
`mode`, `mode_kind`, `host`, and `raw_response`.

### `poll_msa_ticket`

Poll the status of a submitted ticket.

Parameters:

- `ticket_id: str`.
- `host: str = "https://api.colabfold.com"`.

Returns: `ticket_id`, `status`, `host`, and `raw_response`.

### `download_msa_ticket`

Download a completed ticket's result archive and run the same post-processing
as `search_msa` (paired/unpaired layout, template handling, optional plots)
into `<output_dir>/<name>/`.

Parameters:

- `ticket_id: str`.
- `name: str` — output record name.
- `chains: list[str]` — chain sequences that were submitted for the ticket.
- `output_dir: str` — root output directory.
- `mode_kind: Literal["unpaired", "paired"] = "unpaired"`.
- `use_env: bool = True` — must match the value used at submission.
- `start_index: int = 101` — must match the value used at submission.
- `fetch_templates: bool = True`.
- `local_rcsb_database: str | None = None`.
- `generate_plots: bool = True`.
- `host: str = "https://api.colabfold.com"`.

Returns: `ticket_id`, `name`, `output_dir`, `mode_kind`, `files`, `plots`,
`m8_files`, `template_files`, `report`, and `a3m_summaries`.

### `validate_protein_sequences`

Parse and validate FASTA text, a raw sequence, a `:`-separated complex, or a
FASTA file path. Never raises on invalid sequences.

Parameters:

- `sequences: str`.

Returns:

```json
{
  "valid": true,
  "records": [
    {
      "name": "complex",
      "chains": ["MKTAA", "GGCVV"],
      "chain_lengths": [5, 5],
      "total_length": 10
    }
  ],
  "errors": []
}
```

### `merge_a3m_files`

Merge multiple A3M files into one, optionally writing the merged result to
disk.

Parameters:

- `file_paths: list[str]` — input A3M files.
- `output_path: str | None = None` — if provided, parent directories are
  created and the merged content is written there.
- `max_inline_chars: int = 20000` — inline content truncation limit when
  `output_path` is `None`.

Returns:

- With `output_path`: `output_path`, `num_input_files`, `summary` (an
  `inspect_a3m` result for the written file).
- Without `output_path`: `num_input_files`, `total_chars`, `truncated`,
  `content` (up to `max_inline_chars` characters).

### `inspect_a3m_file`

Return summary statistics for an A3M file.

Parameters:

- `a3m_path: str`.
- `preview_headers: int = 10` — number of sample headers to include.

Returns: `path`, `num_sequences`, `query_header`, `query_length`,
`mean_coverage`, `min_position_coverage`, `max_position_coverage`, and
`sample_headers`. Lowercase A3M insertion letters are stripped when computing
alignment column lengths and coverage; coverage is the fraction of sequences
with a non-gap residue at each query position.

## Standalone CLI

The `colabfold-msa` command is a drop-in replacement for the search workflow
(no MCP client needed):

```bash
colabfold-msa -i "MTSENLYFQG" -o ./msa_out
```

Input can be a raw sequence, inline FASTA, a `:`-separated complex, or a FASTA
file path:

```bash
# Multi-chain complex
colabfold-msa -i $'>complex\nAAA:BBB' -o ./msa_out --pair-mode paired+unpaired

# From a FASTA file, without environmental DB or plots
colabfold-msa -i proteins.fasta -o ./msa_out --no-env --no-plots

# Use a local RCSB mirror for template structures
colabfold-msa -i proteins.fasta -o ./msa_out --local-rcsb-database /mnt/data/public/RCSB
```

Options:

| Option | Description |
| --- | --- |
| `-i, --input` | Required. FASTA file path, inline FASTA text, or raw sequence. |
| `-o, --output` | Required. Output directory. |
| `--pair-mode` | `unpaired` (default), `paired`, or `paired+unpaired`. |
| `--no-env` | Disable the environmental database. |
| `--no-filter` | Disable MSA filtering. |
| `--pair-strategy` | `greedy` (default) or `complete`. |
| `--local-rcsb-database DIR` | Read template structures from a local RCSB mirror. |
| `--fetch-templates` / `--no-fetch-templates` | Enable (default) or skip template structure fetching. |
| `--plots` / `--no-plots` | Enable (default) or skip logo/coverage plots. |
| `--host URL` | MMseqs2 API base URL (default `https://api.colabfold.com`). |
| `--debug` | Enable debug mode. |

Progress and results are written to `stderr`; `--help` text is written to
`stdout`.

## Output Directory Structure & Multi-Chain Convention

### Multi-chain complexes

Use `:` to separate chains within a single record, matching the ColabFold
convention:

```fasta
>complex
CHAINA:CHAINB
```

Each chain is submitted as its own record (`>101`, `>102`, ...) and the
server performs pairing. For unpaired mode each chain is searched
independently. Multiple FASTA records are separate, independent jobs and are
never paired with each other.

### Pair modes

- `unpaired` — chains are searched independently (`ticket/msa`); results are
  split per chain. No padded whole-complex merge is produced.
- `paired` — chains are submitted to `ticket/pair`; server-paired results are
  merged row-wise into a whole-complex `paired.a3m`, with per-chain sections
  kept alongside.
- `paired+unpaired` — runs both and writes each mode into its own subdirectory.

### Directory layout

```text
msa_out/
  seq_name/
    unpaired/
      uniref.a3m                 # raw server file, preserved verbatim
      bfd.*.a3m                  # raw environmental DB file (when use_env)
      unpaired_0.a3m, ...        # per-chain split files (single chain: unpaired.a3m)
      logo_0.png / coverage_0.png, ...  # plots per chain (single chain: logo.png)
      pdb70.m8                   # raw template hits, preserved verbatim
      pdb70_0.m8, pdb70_1.m8, ...  # per-chain template hits (single chain: none)
      templates/                 # template CIFs named {pdb}_{chain}.cif
    paired/
      paired.a3m                 # whole-complex paired MSA
      paired_0.a3m, paired_1.a3m, ...  # per-chain sections (single chain: none)
      logo.png / coverage.png    # whole-complex plots
      logo_0.png / coverage_0.png, ...  # per-chain plots (single chain: none)
    msa.sh
  .template_cache/               # temporary cache, removed automatically
```

An unrequested or hit-less mode directory is still created with query-only
fallback files so downstream paths stay stable. Plots are only generated for
real hits (not query-only fallbacks).

## Rate Limits

The public ColabFold MMseqs2 API (`https://api.colabfold.com`) is a shared,
free service with rate limits (`RATELIMIT`/`UNKNOWN` responses are handled by
the client with waiting and exponential-backoff retries). Please:

- Run searches sequentially and avoid unnecessary retries or parallel bursts.
- Prefer the non-blocking `submit_msa_ticket` → `poll_msa_ticket` →
  `download_msa_ticket` workflow for long jobs so you do not hold a blocking
  call open.
- Respect `RATELIMIT`/maintenance responses and try again later.
- Use `--no-env` or `--fetch-templates/--no-fetch-templates` when those steps
  are not needed to reduce server and RCSB load.
- Point `host` / `--host` at your own MMseqs2 API deployment if you need
  heavier usage.

## Local RCSB Mirror

By default, template CIF structures are downloaded from RCSB. If you have a
local RCSB divided-PDB rsync mirror, pass its root directory with
`--local-rcsb-database DIR` (CLI) or `local_rcsb_database=...` (MCP tools).
The client then reads `{db_root}/{id[1:3]}/pdb{id}.ent` or `.ent.gz`, converts
the PDB to CIF with biotite, and splits chains locally. To keep only
`pdb70.m8` without fetching any structures, disable template fetching.

## Testing

```bash
uv run pytest
```

Additional manual checks:

```bash
uv run colabfold-msa-mcp --help
uv run colabfold-msa --help
```

## Acknowledgments & Citation

`colabfold-msa-mcp` is an independent, unofficial MCP server and CLI client for
the public [ColabFold](https://github.com/sokrypton/ColabFold) MMseqs2 MSA API
(`https://api.colabfold.com`). The MSA coverage plotting logic (`viz.py`) and
MMseqs2 / paired-MSA conventions are adapted from ColabFold (MIT License).

If you use results generated through the ColabFold MMseqs2 API in academic work,
please cite ColabFold and MMseqs2:

- Mirdita, M., Schütze, K., Moriwaki, Y., Heo, L., Ovchinnikov, S., &
  Steinegger, M. (2022). ColabFold: making protein folding accessible to all.
  *Nature Methods*, 19(6), 679–682. https://doi.org/10.1038/s41592-022-01488-1
- Steinegger, M., & Söding, J. (2017). MMseqs2 enables sensitive protein
  sequence searching for the analysis of massive data sets. *Nature
  Biotechnology*, 35(11), 1026–1028. https://doi.org/10.1038/nbt.3988

## License

MIT © 2026 Fanlin Wang. See [LICENSE](LICENSE) and [NOTICE](NOTICE) for
third-party ColabFold attribution.
