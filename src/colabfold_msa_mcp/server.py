"""FastMCP server exposing ColabFold MSA tools.

All network, disk, and matplotlib work is moved off the asyncio event loop
with ``asyncio.to_thread``. Diagnostics go to stderr only: MCP stdio transport
reserves stdout exclusively for JSON-RPC messages.
"""

import argparse
import asyncio
import os
from typing import Literal

from mcp.server.fastmcp import FastMCP

from .api import (
    poll_ticket,
    resolve_endpoint_and_mode,
    submit_ticket,
)
from .http import DEFAULT_HOST
from .io import (
    inspect_a3m,
    merge_a3m,
    parse_sequence_input,
    validate,
)
from .pipeline import (
    process_downloaded_ticket,
    run_search,
)

INSTRUCTIONS = """\
ColabFold MSA server backed by the public ColabFold MMseqs2 API
(https://api.colabfold.com) for MSA and template search.

Sequence conventions:
- A single record is one sequence (e.g. "MTSENLYFQG") or FASTA text.
- Multi-chain complexes use ':' between chains in one record, e.g.
  ">complex\\nCHAINA:CHAINB". Each chain is submitted separately with numeric
  IDs (>101, >102, ...) and paired server-side when pairing is requested.
- Multiple FASTA records are independent jobs and are never paired with each
  other.

Pair modes:
- "unpaired": chains are searched independently (ticket/msa); results are
  split per chain.
- "paired": chains are paired server-side (ticket/pair) and merged into one
  whole-complex paired.a3m, with per-chain files kept alongside.
- "paired+unpaired": runs both and writes separate paired/ and unpaired/
  subdirectories.

Blocking vs non-blocking workflow:
- search_msa runs the full submit -> poll -> download -> post-process flow and
  blocks until done; use it for short/simple jobs.
- For long jobs or to avoid long-held calls, use submit_msa_ticket (one record),
  then poll_msa_ticket until status is COMPLETE, then download_msa_ticket with
  the same ticket_id, name, chains, mode_kind, use_env, start_index and host.

Public API rate limits:
- https://api.colabfold.com is a shared free service with rate limits
  (RATELIMIT/UNKNOWN responses are retried with backoff). Run searches
  sequentially, avoid parallel bursts, reuse tickets instead of resubmitting,
  and try again later when rate limited or under maintenance.
"""

mcp = FastMCP("colabfold-msa", instructions=INSTRUCTIONS)


# ── Synchronous helpers (executed via asyncio.to_thread) ──
def _split_chains(seq: str) -> list[str]:
    return seq.split(":") if ":" in seq else [seq]


def _parse_and_validate(sequences: str) -> list[tuple[str, str]]:
    if not isinstance(sequences, str) or not sequences.strip():
        raise ValueError("sequences must be a non-empty sequence or FASTA input")
    named_seqs = parse_sequence_input(sequences)
    if not named_seqs:
        raise ValueError("No sequences found in input")
    validate(named_seqs)
    for name, seq in named_seqs:
        chains = _split_chains(seq)
        if any(not chain for chain in chains):
            raise ValueError(
                f"Sequence '{name}' contains an empty chain; check ':' placement"
            )
    return named_seqs


def _summarize_a3m_files(paths: list[str]) -> dict[str, dict]:
    summaries: dict[str, dict] = {}
    for path in paths:
        if not path or not str(path).lower().endswith(".a3m"):
            continue
        if os.path.isfile(path):
            summaries[str(path)] = inspect_a3m(path)
    return summaries


def _serialize_seq_result(seq_result) -> dict:
    return {
        "files": list(seq_result.files),
        "plots": list(seq_result.plots),
        "m8_files": list(seq_result.m8_files),
        "template_files": list(seq_result.template_files),
        "report": seq_result.report,
        "a3m_summaries": _summarize_a3m_files(seq_result.files),
    }


def _serialize_search_result(result) -> dict:
    return {
        name: _serialize_seq_result(seq_result)
        for name, seq_result in result.per_seq.items()
    }


def _validate_sequences_sync(sequences: str) -> dict:
    errors: list[str] = []
    records: list[dict] = []
    try:
        if not isinstance(sequences, str) or not sequences.strip():
            return {
                "valid": False,
                "records": [],
                "errors": ["sequences must be a non-empty sequence or FASTA input"],
            }
        named_seqs = parse_sequence_input(sequences)
    except Exception as e:  # parsing/reading errors are reported, never raised
        return {"valid": False, "records": [], "errors": [str(e)]}

    if not named_seqs:
        return {
            "valid": False,
            "records": [],
            "errors": ["No sequences found in input"],
        }

    for name, seq in named_seqs:
        chains = _split_chains(seq)
        chain_lengths = [len(chain) for chain in chains]
        records.append(
            {
                "name": name,
                "chains": chains,
                "chain_lengths": chain_lengths,
                "total_length": sum(chain_lengths),
            }
        )
        try:
            validate([(name, seq)])
        except ValueError as e:
            errors.append(str(e))
            continue
        if any(len(chain) == 0 for chain in chains):
            errors.append(f"Sequence '{name}' contains an empty chain")

    return {
        "valid": len(errors) == 0,
        "records": records,
        "errors": errors,
    }


def _merge_a3m_files_sync(
    file_paths: list[str],
    output_path: str | None,
    max_inline_chars: int,
) -> dict:
    if not file_paths:
        raise ValueError("file_paths must contain at least one A3M file path")
    for path in file_paths:
        if not os.path.isfile(path):
            raise ValueError(f"A3M input file does not exist: {path}")
    merged = merge_a3m(list(file_paths))

    if output_path is not None:
        if not isinstance(output_path, str) or not output_path.strip():
            raise ValueError("output_path must be a non-empty path string")
        parent = os.path.dirname(output_path)
        if parent:
            os.makedirs(parent, exist_ok=True)
        with open(output_path, "w", encoding="utf-8") as f:
            f.write(merged)
        return {
            "output_path": output_path,
            "num_input_files": len(file_paths),
            "summary": inspect_a3m(output_path),
        }

    try:
        limit = max(0, int(max_inline_chars))
    except (TypeError, ValueError):
        raise ValueError("max_inline_chars must be a non-negative integer")
    return {
        "num_input_files": len(file_paths),
        "total_chars": len(merged),
        "truncated": len(merged) > limit,
        "content": merged[:limit],
    }


# ── MCP tools ────────────────────────────────────────
@mcp.tool()
async def search_msa(
    sequences: str,
    output_dir: str,
    pair_mode: Literal["unpaired", "paired", "paired+unpaired"] = "unpaired",
    use_env: bool = True,
    use_filter: bool = True,
    pair_strategy: Literal["greedy", "complete"] = "greedy",
    fetch_templates: bool = True,
    local_rcsb_database: str | None = None,
    generate_plots: bool = True,
    host: str = DEFAULT_HOST,
) -> dict:
    """Run a full blocking ColabFold MSA (+ template) search.

    ``sequences`` may be raw sequence text, FASTA text, a ':'-separated
    multi-chain complex, or a path to a FASTA file. Returns output paths and
    per-output A3M summaries. For long jobs prefer the non-blocking ticket
    workflow (submit_msa_ticket -> poll_msa_ticket -> download_msa_ticket).
    """
    if pair_mode not in ("unpaired", "paired", "paired+unpaired"):
        raise ValueError(
            f"Invalid pair_mode {pair_mode!r}; expected 'unpaired', "
            "'paired', or 'paired+unpaired'"
        )
    if pair_strategy not in ("greedy", "complete"):
        raise ValueError(
            f"Invalid pair_strategy {pair_strategy!r}; expected 'greedy' or "
            "'complete'"
        )
    if not output_dir or not str(output_dir).strip():
        raise ValueError("output_dir must be a non-empty directory path")

    named_seqs = await asyncio.to_thread(_parse_and_validate, sequences)
    result = await asyncio.to_thread(
        run_search,
        named_seqs,
        output_dir,
        pair_mode=pair_mode,
        use_env=use_env,
        use_filter=use_filter,
        host=host,
        pair_strategy=pair_strategy,
        local_rcsb_database=local_rcsb_database,
        fetch_templates=fetch_templates,
        generate_plots=generate_plots,
    )
    per_seq = await asyncio.to_thread(_serialize_search_result, result)
    return {
        "output_dir": output_dir,
        "pair_mode": pair_mode,
        "per_seq": per_seq,
        "templates": result.templates,
    }


@mcp.tool()
async def submit_msa_ticket(
    sequence: str,
    mode_kind: Literal["unpaired", "paired"] = "unpaired",
    use_env: bool = True,
    use_filter: bool = True,
    pair_strategy: Literal["greedy", "complete"] = "greedy",
    start_index: int = 101,
    host: str = DEFAULT_HOST,
) -> dict:
    """Submit one sequence record as a non-blocking ColabFold MSA ticket.

    ``sequence`` must be one record: a single chain, a ':'-separated
    multi-chain complex, or a one-record FASTA input. Multiple records are
    rejected; use ':' to separate chains of a complex. Poll the returned
    ticket_id with poll_msa_ticket, then fetch results with download_msa_ticket.
    """
    named_seqs = await asyncio.to_thread(_parse_and_validate, sequence)
    if len(named_seqs) != 1:
        raise ValueError(
            f"submit_msa_ticket takes exactly one sequence record, got "
            f"{len(named_seqs)}; submit each record separately or use ':' to "
            "separate chains of a multi-chain complex"
        )
    name, seq = named_seqs[0]
    chains = _split_chains(seq)
    if mode_kind not in ("unpaired", "paired"):
        raise ValueError(
            f"Invalid mode_kind {mode_kind!r}; expected 'unpaired' or 'paired'"
        )
    endpoint, mode = resolve_endpoint_and_mode(
        mode_kind,
        use_env=use_env,
        use_filter=use_filter,
        pair_strategy=pair_strategy,
    )
    resp, Ms = await asyncio.to_thread(
        submit_ticket,
        chains,
        endpoint,
        mode,
        host=host,
        start_index=start_index,
    )
    return {
        "ticket_id": resp.get("id"),
        "status": resp.get("status"),
        "name": name,
        "chains": chains,
        "chain_ids": Ms,
        "endpoint": endpoint,
        "mode": mode,
        "mode_kind": mode_kind,
        "host": host,
        "raw_response": resp,
    }


@mcp.tool()
async def poll_msa_ticket(
    ticket_id: str,
    host: str = DEFAULT_HOST,
) -> dict:
    """Poll the current status of a ColabFold MSA ticket."""
    if not isinstance(ticket_id, str) or not ticket_id.strip():
        raise ValueError("ticket_id must be a non-empty string")
    resp = await asyncio.to_thread(poll_ticket, ticket_id, host=host)
    return {
        "ticket_id": ticket_id,
        "status": resp.get("status"),
        "host": host,
        "raw_response": resp,
    }


@mcp.tool()
async def download_msa_ticket(
    ticket_id: str,
    name: str,
    chains: list[str],
    output_dir: str,
    mode_kind: Literal["unpaired", "paired"] = "unpaired",
    use_env: bool = True,
    start_index: int = 101,
    fetch_templates: bool = True,
    local_rcsb_database: str | None = None,
    generate_plots: bool = True,
    host: str = DEFAULT_HOST,
) -> dict:
    """Download a completed ticket and post-process it into output_dir/name/.

    Use the same name, chains, mode_kind, use_env, start_index, and host that
    were used when submitting the ticket. Runs the same paired/unpaired layout,
    template handling, and optional plot generation as search_msa.
    """
    if not isinstance(ticket_id, str) or not ticket_id.strip():
        raise ValueError("ticket_id must be a non-empty string")
    if not isinstance(name, str) or not name.strip():
        raise ValueError("name must be a non-empty string")
    if not output_dir or not str(output_dir).strip():
        raise ValueError("output_dir must be a non-empty directory path")
    if mode_kind not in ("unpaired", "paired"):
        raise ValueError(
            f"Invalid mode_kind {mode_kind!r}; expected 'unpaired' or 'paired'"
        )
    chain_list = list(chains) if chains is not None else []
    if not chain_list:
        raise ValueError("chains must contain at least one chain sequence")
    if any(not isinstance(chain, str) or not chain for chain in chain_list):
        raise ValueError("chains must contain only non-empty strings")
    validate([(name, ":".join(chain_list))])

    result = await asyncio.to_thread(
        process_downloaded_ticket,
        ticket_id,
        name,
        chain_list,
        output_dir,
        mode_kind=mode_kind,
        use_env=use_env,
        host=host,
        start_index=start_index,
        local_rcsb_database=local_rcsb_database,
        fetch_templates=fetch_templates,
        generate_plots=generate_plots,
    )
    a3m_summaries = await asyncio.to_thread(
        _summarize_a3m_files, result.files
    )
    return {
        "ticket_id": ticket_id,
        "name": name,
        "output_dir": output_dir,
        "mode_kind": mode_kind,
        "files": list(result.files),
        "plots": list(result.plots),
        "m8_files": list(result.m8_files),
        "template_files": list(result.template_files),
        "report": result.report,
        "a3m_summaries": a3m_summaries,
    }


@mcp.tool()
async def validate_protein_sequences(sequences: str) -> dict:
    """Parse and validate FASTA text, a raw sequence, a complex, or a FASTA path.

    Never raises on invalid sequences; returns {"valid", "records", "errors"}
    with per-record chain lists, chain lengths, and total length.
    """
    return await asyncio.to_thread(_validate_sequences_sync, sequences)


@mcp.tool()
async def merge_a3m_files(
    file_paths: list[str],
    output_path: str | None = None,
    max_inline_chars: int = 20000,
) -> dict:
    """Merge multiple A3M files, optionally writing the result to output_path.

    With output_path, creates parent directories, writes the merged A3M, and
    returns its inspect_a3m summary. Without output_path, returns total size
    and content truncated to max_inline_chars.
    """
    return await asyncio.to_thread(
        _merge_a3m_files_sync, file_paths, output_path, max_inline_chars
    )


@mcp.tool()
async def inspect_a3m_file(a3m_path: str, preview_headers: int = 10) -> dict:
    """Return summary statistics for an A3M file (sequences, lengths, coverage)."""
    if not isinstance(a3m_path, str) or not a3m_path.strip():
        raise ValueError("a3m_path must be a non-empty path string")
    return await asyncio.to_thread(
        inspect_a3m, a3m_path, preview_headers=preview_headers
    )


def main(argv: list[str] | None = None) -> None:
    """Run the colabfold-msa MCP server."""
    parser = argparse.ArgumentParser(
        prog="colabfold-msa-mcp",
        description=(
            "ColabFold MSA MCP server (FastMCP). Exposes MSA search, ticket, "
            "validation, merge, and A3M inspection tools over MCP."
        ),
    )
    parser.add_argument(
        "--transport",
        choices=["stdio", "sse", "streamable-http"],
        default="stdio",
        help="MCP transport (default: stdio)",
    )
    parser.add_argument(
        "--host",
        default="127.0.0.1",
        help="HTTP bind host for sse/streamable-http transports "
        "(default: 127.0.0.1)",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=8000,
        help="HTTP bind port for sse/streamable-http transports (default: 8000)",
    )
    args = parser.parse_args(argv)
    if args.transport != "stdio":
        mcp.settings.host = args.host
        mcp.settings.port = args.port
    mcp.run(transport=args.transport)


server_main = main


if __name__ == "__main__":
    main()
