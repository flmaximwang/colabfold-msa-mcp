"""Paired multi-chain MSA submission and result merging.

ColabFold convention: a record separates chains with ``':'``; on submission
the chains become separate records (``>101``, ``>102``, ...) sent to the
``ticket/pair`` endpoint and the server pairs them. On return, the chain
sections are concatenated row by row into a whole-complex ``paired.a3m``
(the expansion performed by ColabFold's ``pair_sequences``), while the raw
per-chain sections are retained as ``paired_0.a3m``, ``paired_1.a3m``, ....

When the mode is not requested (``active=False``) or the server returns no
results, a query-only fallback file is written so downstream paths are
always present.
"""

import os
import sys
from typing import List, Tuple

from .api import _paired_mode, _submit_and_download
from .io import _extract_and_clean, _read_a3m_lines, _split_a3m_sections


def _merge_paired_a3m(lines: List[str], n_chains: int) -> str:
    """Merge per-chain paired sections into a whole-complex A3M.

    Matches ColabFold's ``pair_sequences``: the server guarantees equal row
    counts per section with corresponding rows (missing partners padded with
    ``DUMMY``/``-``), so rows are concatenated: from the second section on,
    header ``>`` becomes ``'\\t'`` and sequence lines are glued directly.
    For a single chain (one section) the lines are returned unchanged.
    """
    sections = _split_a3m_sections(lines)
    if len(sections) <= 1:
        return "\n".join(lines) + "\n"
    if len(sections) != n_chains:
        print(
            f"  [!] server returned {len(sections)} sections, expected "
            f"{n_chains}; merging by actual section count",
            file=sys.stderr,
        )
    n_rows = min(len(s) for s in sections)
    merged: List[str] = []
    for i in range(n_rows):
        parts = []
        for j, sec in enumerate(sections):
            line = sec[i]
            if line.startswith(">") and j > 0:
                line = "\t" + line[1:]
            parts.append(line)
        merged.append("".join(parts))
    return "\n".join(merged) + "\n"


def _write_query_only(
    chains: List[str], mode_dir: str, M0: int = 101
) -> Tuple[List[str], List[int]]:
    """Write fallback files containing only the query sequences.

    Single chain -> ``paired.a3m``; multiple chains -> ``paired.a3m`` (merged
    form) plus ``paired_0.a3m``, ``paired_1.a3m``, ....
    """
    files: List[str] = []
    # paired.a3m: merged query-only form (tab-joined headers for multi-chain)
    synthetic: List[str] = []
    for i, seq in enumerate(chains):
        synthetic.append(f">{M0 + i}")
        synthetic.append(seq)
    p = os.path.join(mode_dir, "paired.a3m")
    with open(p, "w") as f:
        f.write(_merge_paired_a3m(synthetic, len(chains)))
    files.append(p)
    if len(chains) > 1:
        for i, seq in enumerate(chains):
            p = os.path.join(mode_dir, f"paired_{i}.a3m")
            with open(p, "w") as f:
                f.write(f">{M0 + i}\n{seq}\n")
            files.append(p)
    return files, list(range(M0, M0 + len(chains)))


def process_paired_tar(
    tar_gz: str,
    chains: List[str],
    tmp: str,
    job_dir: str,
) -> Tuple[List[str], bool]:
    """Extract a paired result tar.gz and lay out ``job_dir/paired/``.

    Returns ``(a3m_files, had_hits)`` where ``had_hits`` indicates whether
    the server returned real hits beyond the query rows.
    """
    os.makedirs(tmp, exist_ok=True)
    _extract_and_clean(tar_gz, tmp)
    mode_dir = os.path.join(job_dir, "paired")
    os.makedirs(mode_dir, exist_ok=True)

    src = os.path.join(tmp, "pair.a3m")  # original filename inside the tar
    if not os.path.isfile(src):
        files, _ = _write_query_only(chains, mode_dir)
        return files, False

    lines = _read_a3m_lines(src)
    text = _merge_paired_a3m(lines, len(chains))
    dst = os.path.join(mode_dir, "paired.a3m")
    with open(dst, "w") as f:
        f.write(text)
    files = [dst]

    sections = _split_a3m_sections(lines)
    had_hits = len(lines) > len(chains)
    if len(chains) > 1:
        for i in range(len(chains)):
            if i < len(sections):
                p = os.path.join(mode_dir, f"paired_{i}.a3m")
                with open(p, "w") as f:
                    f.write("\n".join(sections[i]) + "\n")
                files.append(p)
    return files, had_hits


def run_paired(
    chains: List[str],
    tmp: str,
    job_dir: str,
    use_env: bool,
    pair_strategy: str,
    host: str,
    ua: str,
    active: bool = True,
) -> Tuple[List[str], List[int], bool]:
    """Submit a paired job (``ticket/pair``) and lay out ``job_dir/paired/``.

    The server returns a ``pair.a3m`` containing all chain sections
    (``>101``, ``>102``, ...), merged row by row into the whole-complex
    ``paired.a3m``; for multiple chains each raw chain section is also
    written as ``paired_0.a3m``, ``paired_1.a3m``, ....

    Returns
    -------
    (a3m_files, Ms, had_hits)
        ``a3m_files`` is the list of written files, ``Ms`` the submission
        indices, and ``had_hits`` whether the server returned real hits
        (deciding whether plots are produced).
    """
    mode_dir = os.path.join(job_dir, "paired")
    os.makedirs(mode_dir, exist_ok=True)

    if not active:
        files, Ms = _write_query_only(chains, mode_dir)
        return files, Ms, False

    tar_gz, Ms = _submit_and_download(
        chains,
        tmp,
        "ticket/pair",
        _paired_mode(use_env, pair_strategy),
        host,
        ua,
        tar_name="out_paired.tar.gz",
    )
    files, had_hits = process_paired_tar(tar_gz, chains, tmp, job_dir)
    return files, Ms, had_hits
