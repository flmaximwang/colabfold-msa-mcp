"""MMseqs2 API ticket lifecycle: submit -> poll -> download.

Mode strings (``_unpaired_mode`` / ``_paired_mode``) are part of the MMseqs2
API protocol. HTTP transport lives in :mod:`colabfold_msa_mcp.http`; retry
policy lives here.
"""

import os
import random
import sys
import time
from typing import List, Tuple
from urllib.error import HTTPError, URLError

from .http import DEFAULT_HOST, DEFAULT_UA, _download, _get, _post


def _submit(
    seqs: List[str],
    host: str,
    endpoint: str,
    mode: str,
    ua: str,
    N: int = 101,
) -> Tuple[dict, List[int]]:
    """Submit an MSA job with exponential-backoff retries.

    Returns ``(response, Ms)`` where ``Ms = [N, N + 1, ...]``.
    """
    query = "\n".join(f">{N + i}\n{seq}" for i, seq in enumerate(seqs))
    Ms = list(range(N, N + len(seqs)))
    wait = 2
    for attempt in range(10):
        try:
            return (
                _post(f"{host}/{endpoint}", {"q": query, "mode": mode}, ua),
                Ms,
            )
        except (URLError, HTTPError, OSError) as e:
            print(
                f"  [!] submit error: {e} (attempt {attempt + 1}/10)",
                file=sys.stderr,
            )
            time.sleep(wait)
            wait = min(wait * 2, 60)
    raise RuntimeError("submit failed after maximum retries")


def _poll(ticket_id: str, host: str, ua: str) -> dict:
    """Poll job status with exponential-backoff retries."""
    wait = 2
    for attempt in range(10):
        try:
            return _get(f"{host}/ticket/{ticket_id}", ua)
        except (URLError, HTTPError, OSError) as e:
            print(
                f"  [!] status poll error: {e} (attempt {attempt + 1}/10)",
                file=sys.stderr,
            )
            time.sleep(wait)
            wait = min(wait * 2, 60)
    raise RuntimeError("status poll failed after maximum retries")


def _download_ticket(
    ticket_id: str, out_path: str, host: str, ua: str
) -> None:
    """Download the result tar.gz for a ticket."""
    wait = 2
    for attempt in range(10):
        try:
            return _download(
                f"{host}/result/download/{ticket_id}", out_path, ua
            )
        except (URLError, HTTPError, OSError) as e:
            print(
                f"  [!] download error: {e} (attempt {attempt + 1}/10)",
                file=sys.stderr,
            )
            time.sleep(wait)
            wait = min(wait * 2, 60)
    raise RuntimeError("download failed after maximum retries")


def _submit_and_download(
    seqs: List[str],
    out_dir: str,
    endpoint: str,
    mode: str,
    host: str,
    ua: str,
    tar_name: str = "out.tar.gz",
) -> Tuple[str, List[int]]:
    """Submit -> poll -> download. Returns ``(tar_gz_path, Ms)``."""
    tar_gz = os.path.join(out_dir, tar_name)

    print(
        f"  [->] submitting {len(seqs)} sequence(s) [mode={mode}]...",
        file=sys.stderr,
    )
    N = 101
    timeout_count = 0
    while True:
        out, Ms = _submit(seqs, host, endpoint, mode, ua, N)

        # Rate limit / unknown -> wait and resubmit
        while out.get("status") in ("UNKNOWN", "RATELIMIT"):
            s = 5 + random.randint(0, 5)
            print(
                f"  [!] {out['status']}, waiting {s}s before resubmitting...",
                file=sys.stderr,
            )
            time.sleep(s)
            out, Ms = _submit(seqs, host, endpoint, mode, ua, N)

        if out.get("status") == "ERROR":
            raise RuntimeError("MMseqs2 API returned ERROR")
        if out.get("status") == "MAINTENANCE":
            raise RuntimeError("MMseqs2 API is under maintenance, try later")

        tid = out["id"]
        stat = out
        prev_status = ""
        while stat.get("status") in ("UNKNOWN", "RUNNING", "PENDING"):
            status = stat.get("status", "UNKNOWN")
            if status != prev_status:
                print(f"  [~] MSA: {status}", file=sys.stderr)
                prev_status = status
            time.sleep(5 + random.randint(0, 5))
            stat = _poll(tid, host, ua)

        if stat.get("status") == "COMPLETE":
            print("  [ok] MSA: COMPLETE", file=sys.stderr)
            _download_ticket(tid, tar_gz, host, ua)
            return tar_gz, Ms
        elif stat.get("status") == "ERROR":
            timeout_count += 1
            if timeout_count >= 3:
                raise RuntimeError(
                    "MMseqs2 job timed out 3 times, giving up retries"
                )
            print(
                f"  [!] job error/timeout (attempt {timeout_count}/3), "
                "resubmitting with incremented seed...",
                file=sys.stderr,
            )
            N += 1
            continue


# ── endpoint / mode ──────────────────────────────────
def _unpaired_mode(use_env: bool, use_filter: bool) -> str:
    if use_filter:
        return "env" if use_env else "all"
    return "env-nofilter" if use_env else "nofilter"


def _paired_mode(use_env: bool, pair_strategy: str) -> str:
    m = "paircomplete" if pair_strategy == "complete" else "pairgreedy"
    return m + "-env" if use_env else m


def resolve_endpoint_and_mode(
    mode_kind: str,
    use_env: bool = True,
    use_filter: bool = True,
    pair_strategy: str = "greedy",
) -> tuple[str, str]:
    """Resolve the ColabFold API endpoint and mode string for a mode kind.

    ``"unpaired"`` maps to ``("ticket/msa", ...)`` and ``"paired"`` maps to
    ``("ticket/pair", ...)``. Any other value raises :class:`ValueError`.
    """
    if mode_kind == "unpaired":
        return "ticket/msa", _unpaired_mode(use_env, use_filter)
    if mode_kind == "paired":
        return "ticket/pair", _paired_mode(use_env, pair_strategy)
    raise ValueError(
        f"Unknown mode_kind {mode_kind!r}; expected 'unpaired' or 'paired'"
    )


def submit_ticket(
    chains: list[str],
    endpoint: str,
    mode: str,
    host: str = DEFAULT_HOST,
    ua: str = DEFAULT_UA,
    start_index: int = 101,
) -> tuple[dict, list[int]]:
    """Submit a ticket without waiting and return ``(response, Ms)``."""
    return _submit(chains, host, endpoint, mode, ua, start_index)


def poll_ticket(
    ticket_id: str,
    host: str = DEFAULT_HOST,
    ua: str = DEFAULT_UA,
) -> dict:
    """Poll a ticket once (with transport retries) and return its status."""
    return _poll(ticket_id, host, ua)


def download_ticket(
    ticket_id: str,
    out_path: str,
    host: str = DEFAULT_HOST,
    ua: str = DEFAULT_UA,
) -> None:
    """Download a completed ticket's result tar.gz to ``out_path``."""
    return _download_ticket(ticket_id, out_path, host, ua)
