"""Unpaired MSA submission and result layout.

Each chain is submitted to the ``ticket/msa`` endpoint (the server searches
chains independently and concatenates all chain results in sections of the
same ``uniref.a3m``). On return, results are written to ``job_dir/unpaired/``:

- server raw files are preserved verbatim: ``uniref.a3m``, ``bfd.*.a3m``
  (when ``use_env`` is enabled);
- per-chain files are split by section: ``unpaired_0.a3m``,
  ``unpaired_1.a3m``, ... (concatenating each database's matching chain
  section without padding; a single chain yields ``unpaired.a3m`` with no
  numeric suffix).

No padded whole-complex merge is produced: unpaired chains are searched
independently, so merging them is meaningless.

When the mode is not requested (``active=False``) or the server returns no
results, a query-only fallback file is written so downstream paths are
always present.
"""

import os
import shutil
from typing import List, Tuple

from .api import _submit_and_download, _unpaired_mode
from .io import _extract_and_clean, _read_a3m_lines, _split_a3m_sections


def _write_query_only(
    chains: List[str], mode_dir: str, M0: int = 101
) -> Tuple[List[str], List[int]]:
    """Write fallback files containing only the query sequences.

    Single chain -> ``unpaired.a3m``; multiple chains ->
    ``unpaired_0.a3m``, ``unpaired_1.a3m``, ....
    """
    files: List[str] = []
    if len(chains) == 1:
        p = os.path.join(mode_dir, "unpaired.a3m")
        with open(p, "w") as f:
            f.write(f">{M0}\n{chains[0]}\n")
        files.append(p)
    else:
        for i, seq in enumerate(chains):
            p = os.path.join(mode_dir, f"unpaired_{i}.a3m")
            with open(p, "w") as f:
                f.write(f">{M0 + i}\n{seq}\n")
            files.append(p)
    return files, list(range(M0, M0 + len(chains)))


def process_unpaired_tar(
    tar_gz: str,
    chains: List[str],
    tmp: str,
    job_dir: str,
    use_env: bool,
) -> Tuple[List[str], bool]:
    """Extract an unpaired result tar.gz and lay out ``job_dir/unpaired/``.

    Returns ``(a3m_files, had_hits)`` where ``had_hits`` indicates whether
    the server returned real hits beyond the query rows.
    """
    os.makedirs(tmp, exist_ok=True)
    _extract_and_clean(tar_gz, tmp)
    mode_dir = os.path.join(job_dir, "unpaired")
    os.makedirs(mode_dir, exist_ok=True)

    db_names = ["uniref.a3m"]
    if use_env:
        db_names.append("bfd.mgnify30.metaeuk30.smag30.a3m")

    # Preserve raw server files (uniref.a3m / bfd.*.a3m verbatim, no
    # padding/merging), and split out per-chain files as well.
    raw_paths: List[str] = []
    sections_by_db: List[List[List[str]]] = []
    had_hits = False
    for db in db_names:
        src = os.path.join(tmp, db)
        if not os.path.isfile(src):
            continue
        dst = os.path.join(mode_dir, db)
        shutil.copy2(src, dst)
        raw_paths.append(dst)
        lines = _read_a3m_lines(src)
        sections = _split_a3m_sections(lines)
        sections_by_db.append(sections)
        # At least one query row per chain; more rows than chains implies hits
        if len(lines) > len(chains):
            had_hits = True

    if not sections_by_db:
        # Server tar contains no expected database file -> query-only fallback
        files, _ = _write_query_only(chains, mode_dir)
        return files, False

    files: List[str] = list(raw_paths)
    if len(chains) == 1:
        # Single chain: no numeric suffix
        dst = os.path.join(mode_dir, "unpaired.a3m")
        with open(dst, "w") as f:
            for sections in sections_by_db:
                if sections:
                    f.write("\n".join(sections[0]) + "\n")
        files.append(dst)
    else:
        # One section per chain: concatenate each database's chain section
        for i in range(len(chains)):
            parts: List[str] = []
            for sections in sections_by_db:
                if i < len(sections):
                    parts.append("\n".join(sections[i]) + "\n")
            if parts:
                p = os.path.join(mode_dir, f"unpaired_{i}.a3m")
                with open(p, "w") as f:
                    f.write("".join(parts))
                files.append(p)
    return files, had_hits


def run_unpaired(
    chains: List[str],
    tmp: str,
    job_dir: str,
    use_env: bool,
    use_filter: bool,
    host: str,
    ua: str,
    tar_name: str = "out.tar.gz",
    active: bool = True,
) -> Tuple[List[str], List[int], bool]:
    """Submit an unpaired job (``ticket/msa``) into ``job_dir/unpaired/``.

    When running paired + unpaired together, pass ``tar_name=
    "out_unpaired.tar.gz"`` to avoid colliding with the paired archive in
    the same ``tmp`` directory.

    The server returns a ``uniref.a3m`` containing all chain sections
    (``>101``, ``>102``, ...), split into per-chain files (matching sections
    from each database concatenated without padding).

    Returns
    -------
    (a3m_files, Ms, had_hits)
        ``a3m_files`` is the list of written files, ``Ms`` the submission
        indices, and ``had_hits`` whether the server returned real hits
        (deciding whether plots are produced).
    """
    mode_dir = os.path.join(job_dir, "unpaired")
    os.makedirs(mode_dir, exist_ok=True)

    if not active:
        files, Ms = _write_query_only(chains, mode_dir)
        return files, Ms, False

    tar_gz, Ms = _submit_and_download(
        chains,
        tmp,
        "ticket/msa",
        _unpaired_mode(use_env, use_filter),
        host,
        ua,
        tar_name=tar_name,
    )
    files, had_hits = process_unpaired_tar(tar_gz, chains, tmp, job_dir, use_env)
    return files, Ms, had_hits
