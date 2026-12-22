"""FASTA / A3M file reading, parsing and merging utilities.

Public functions: :func:`parse_fasta`, :func:`validate`, :func:`merge_a3m`,
:func:`parse_sequence_input`, :func:`inspect_a3m`.
Private helpers: tar extraction, A3M line reading, and per-chain section
splitting used by the pipeline.
"""

import os
import re
import tarfile
from typing import List, Optional, Tuple

# Standard one-letter amino acid alphabet accepted by validate().
_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")


# ── FASTA / validation ───────────────────────────────
def parse_fasta(text: str) -> List[Tuple[str, str]]:
    """Parse FASTA text into ``[(name, sequence), ...]``.

    A bare sequence string (no header) yields ``[("default", sequence)]``.
    """
    seqs: List[Tuple[str, str]] = []
    cur_name = "default"
    cur_seq: List[str] = []
    for line in text.strip().splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_seq:
                seqs.append((cur_name, "".join(cur_seq)))
                cur_seq = []
            # Use the part of the header before the first whitespace as name.
            cur_name = s[1:].split()[0] if s[1:].strip() else "default"
        else:
            cur_seq.append(s.upper())
    if cur_seq:
        seqs.append((cur_name, "".join(cur_seq)))
    return seqs


def validate(seqs: List[Tuple[str, str]]) -> None:
    """Validate that sequences are present and contain only valid residues.

    Accepts ``[(name, seq)]``. Multi-chain sequences are separated by ``':'``
    (the ColabFold convention, e.g. ``"AAA:BBB"``) and each chain is
    validated separately.

    Raises
    ------
    ValueError
        If ``seqs`` is empty or a chain contains characters outside the
        standard 20 amino acid alphabet.
    """
    if not seqs:
        raise ValueError("No sequences provided")
    for name, s in seqs:
        for chain in s.upper().split(":"):
            bad = set(chain) - _AMINO_ACIDS
            if bad:
                raise ValueError(
                    f"Sequence '{name}' contains invalid amino acid "
                    f"characters: {sorted(bad)}"
                )


def merge_a3m(file_list: List[str]) -> str:
    """Merge multiple A3M files into a single string."""
    parts = []
    for f in file_list:
        with open(f) as fh:
            parts.append(fh.read().rstrip() + "\n")
    return "".join(parts)


def parse_sequence_input(raw: str) -> List[Tuple[str, str]]:
    """Parse user input into ``[(name, sequence), ...]``.

    ``raw`` may be:

    * a directory -> raises :class:`ValueError`
    * a path to a FASTA file -> read and :func:`parse_fasta`
    * inline FASTA text (starts with ``>``) -> :func:`parse_fasta`
    * a bare sequence string -> ``[("default", raw.strip().upper())]``
    """
    if os.path.isdir(raw):
        raise ValueError(
            f"'{raw}' is a directory; pass a FASTA file path, FASTA text, "
            "or a sequence string"
        )
    if os.path.isfile(raw):
        with open(raw) as f:
            return parse_fasta(f.read())
    if raw.lstrip().startswith(">"):
        return parse_fasta(raw)
    return [("default", raw.strip().upper())]


def inspect_a3m(a3m_path: str, preview_headers: int = 10) -> dict:
    """Return summary statistics for an A3M file.

    Lowercase letters (A3M insertion columns) are stripped before computing
    alignment column lengths and coverage. Coverage is the fraction of
    sequences with a non-gap residue at each query position.

    Returns
    -------
    dict
        Keys: ``path``, ``num_sequences``, ``query_header``,
        ``query_length``, ``mean_coverage``, ``min_position_coverage``,
        ``max_position_coverage``, ``sample_headers``.
    """
    headers: list[str] = []
    sequences: list[str] = []
    cur_header: Optional[str] = None
    cur_seq: list[str] = []

    for line in _read_a3m_lines(a3m_path):
        if line.startswith(">"):
            if cur_header is not None:
                headers.append(cur_header)
                sequences.append("".join(cur_seq))
            cur_header = line[1:].strip()
            cur_seq = []
        else:
            if cur_header is None:
                cur_header = "default"
            cur_seq.append(
                "".join(
                    c for c in line if not c.isspace() and not c.islower()
                )
            )
    if cur_header is not None:
        headers.append(cur_header)
        sequences.append("".join(cur_seq))

    num_sequences = len(sequences)
    query_header = headers[0] if headers else ""
    query_length = len(sequences[0]) if sequences else 0
    limit = max(0, preview_headers)
    sample_headers = headers[:limit]

    if num_sequences == 0 or query_length == 0:
        mean_coverage = 0.0
        min_coverage = 0.0
        max_coverage = 0.0
    else:
        covered = [0] * query_length
        for seq in sequences:
            aligned = seq[:query_length].ljust(query_length, "-")
            for i, char in enumerate(aligned):
                if char not in "-.":
                    covered[i] += 1
        coverage = [c / num_sequences for c in covered]
        mean_coverage = sum(coverage) / query_length
        min_coverage = min(coverage)
        max_coverage = max(coverage)

    return {
        "path": str(a3m_path),
        "num_sequences": num_sequences,
        "query_header": query_header,
        "query_length": query_length,
        "mean_coverage": float(mean_coverage),
        "min_position_coverage": float(min_coverage),
        "max_position_coverage": float(max_coverage),
        "sample_headers": sample_headers,
    }


# ── tar.gz extraction ────────────────────────────────
def _extract_and_clean(tar_gz: str, out_dir: str) -> None:
    """Extract ``tar_gz`` into ``out_dir`` and delete the archive."""
    if not os.path.isfile(tar_gz):
        raise FileNotFoundError(f"cached tar.gz does not exist: {tar_gz}")
    os.makedirs(out_dir, exist_ok=True)
    with tarfile.open(tar_gz) as tar:
        try:
            tar.extractall(out_dir, filter="data")
        except TypeError:
            # Python versions without the extraction filter parameter.
            tar.extractall(out_dir)
    os.remove(tar_gz)


# ── A3M reading / splits ─────────────────────────────
def _read_a3m_lines(path: str) -> List[str]:
    """Read an A3M file, stripping NUL bytes and empty lines.

    Server-returned A3M files may have ``\\x00`` before section headers (e.g.
    ``>102``) and at line ends (mmseqs2 NUL terminators); clean them first.
    """
    lines: List[str] = []
    with open(path, "rb") as f:
        for raw in f:
            l = (
                raw.decode("utf-8", "ignore")
                .rstrip("\n")
                .strip("\x00")
                .lstrip("\x00")
            )
            if l.strip():
                lines.append(l)
    return lines


def _split_a3m_sections(lines: List[str]) -> List[List[str]]:
    """Split A3M lines into chain sections at numeric query headers (>N).

    Each submitted chain corresponds to one section (in submission order);
    a section contains the chain's query plus all hit lines (header + seq).
    """
    sections: List[List[str]] = []
    cur: Optional[List[str]] = None
    for l in lines:
        if re.fullmatch(r">\d+", l):
            cur = []
            sections.append(cur)
        if cur is not None:
            cur.append(l)
    return sections
