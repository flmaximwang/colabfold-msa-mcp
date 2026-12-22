"""MSA pipeline orchestration and result layout.

Single chain::

    from colabfold_msa_mcp.pipeline import run_search
    result = run_search([("my_protein", "MTSENLYFQG...")], "msa_out/")
    # result.per_seq["my_protein"].files  -> per-database a3m paths
    # result.per_seq["my_protein"].plots  -> [logo.png, ...]

Multi-chain complex (one record, chains separated by ':' per the ColabFold
convention; used for paired mode)::

    result = run_search([("complex", "SEQ1...:SEQ2...")], "msa_out/",
                        pair_mode="paired")
    # Each chain is submitted as a separate record (>101, >102, ...), paired
    # server-side, and merged into one whole-complex a3m:
    # msa_out/complex/paired/paired.a3m

Multiple records = multiple independent jobs (submitted separately, not
paired with each other)::

    result = run_search([("prot_A", "SEQ1..."), ("prot_B", "SEQ2...")],
                        "msa_out/")
    # Outputs msa_out/prot_A/, msa_out/prot_B/

Output layout (per mode subdirectory; an unrequested/empty mode directory
is still created with query-only files; a3m results are per-chain split
files, no merged unpaired form)::

    msa_out/
      seq_name/
        unpaired/            (unpaired mode results)
          uniref.a3m         (server raw file, preserved verbatim)
          bfd.*.a3m          (environment DB raw file, when enabled)
          unpaired_0.a3m, unpaired_1.a3m, ...  (per-chain; single chain -> unpaired.a3m)
          logo_0.png / coverage_0.png, ...     (per-chain; single chain -> logo.png)
          pdb70.m8           (server raw file, preserved verbatim)
          pdb70_0.m8, pdb70_1.m8, ...          (per-chain template hits; none for single chain)
          templates/         (template CIFs named {pdb}_{chain}.cif)
        paired/              (paired mode results)
          paired.a3m         (whole-complex paired MSA, row-wise concatenated)
          paired_0.a3m, paired_1.a3m, ...      (raw per-chain sections; none for single chain)
          logo.png / coverage.png              (whole complex)
          logo_0.png / coverage_0.png, ...     (per-chain; none for single chain)
        msa.sh
      .template_cache/       (temporary cache, automatically removed)
"""

import os
import shutil
import sys
import tempfile
from dataclasses import dataclass, field
from typing import Optional

from . import api as _api
from .api import download_ticket
from .http import DEFAULT_HOST, DEFAULT_UA
from .paired import process_paired_tar, run_paired
from .template import _handle_templates
from .unpaired import process_unpaired_tar, run_unpaired
from .viz import generate_coverage_plot, generate_logo


_ORIGINAL_DOWNLOAD_TICKET = download_ticket


def _call_download_ticket(
    ticket_id: str, out_path: str, host: str, ua: str
) -> None:
    """Call the ticket downloader, honoring patches on either module."""
    fn = download_ticket
    if fn is _ORIGINAL_DOWNLOAD_TICKET:
        fn = _api.download_ticket
    fn(ticket_id, out_path, host=host, ua=ua)


# ── Return types ─────────────────────────────────────
@dataclass
class SeqResult:
    """Search results for one sequence record."""

    files: list[str]
    plots: list[str]
    report: str = ""
    m8_files: list[str] = field(default_factory=list)
    template_files: list[str] = field(default_factory=list)


@dataclass
class SearchResult:
    """Complete search results across all sequences."""

    per_seq: dict[str, SeqResult]
    merged: str = ""
    templates: dict | None = None


# ── Shared post-processing ───────────────────────────
def _postprocess_job(
    name: str,
    seq: str,
    out_dir: str,
    job_dir: str,
    tmp: str,
    a3m_files: list[str],
    Ms: list[int],
    paired_had_hits: bool,
    unpaired_had_hits: bool,
    host: str,
    ua: str,
    local_rcsb_database: Optional[str],
    fetch_templates: bool,
    generate_plots: bool,
) -> tuple[SeqResult, dict]:
    """Run templates, msa.sh copy and optional plots for a laid-out job."""
    # ── Templates (only the msa ticket attaches pdb70.m8) ──
    template_meta = _handle_templates(
        tmp,
        out_dir,
        Ms,
        [(name, seq)],
        host,
        ua,
        local_rcsb_database,
        fetch_templates,
    )

    # ── msa.sh ─────────────────────────────────────────
    msa_sh = os.path.join(tmp, "msa.sh")
    if os.path.isfile(msa_sh):
        shutil.copy2(msa_sh, os.path.join(job_dir, "msa.sh"))

    result = SeqResult(files=list(a3m_files), plots=[], report="")
    meta = template_meta.get(name, {})
    if meta:
        result.m8_files = list(meta.get("m8_files", []))
        result.template_files = list(meta.get("cif_files", []))

    # ── logo + coverage (split per-chain files + whole paired.a3m) ──
    if generate_plots:
        for f in a3m_files:
            mode_dir = os.path.dirname(f)
            base = os.path.basename(f)
            # Plot targets: per-chain split files (unpaired_N/paired_N,
            # no suffix for single chain) + whole-complex paired.a3m
            if not (
                base.startswith("unpaired_")
                or base.startswith("paired_")
                or base == "unpaired.a3m"
                or base == "paired.a3m"
            ):
                continue
            # Do not plot query-only fallbacks (no real hits)
            if base.startswith("unpaired_") or base == "unpaired.a3m":
                if not unpaired_had_hits:
                    continue
            else:
                if not paired_had_hits:
                    continue
            logo_path = os.path.join(mode_dir, "logo.png")
            cov_path = os.path.join(mode_dir, "coverage.png")
            # Per-chain split files: plot names carry the chain index
            if base.startswith("unpaired_") or base.startswith("paired_"):
                idx = base.rsplit("_", 1)[1].split(".")[0]
                logo_path = os.path.join(mode_dir, f"logo_{idx}.png")
                cov_path = os.path.join(mode_dir, f"coverage_{idx}.png")
            if generate_logo(f, logo_path):
                result.plots.append(logo_path)
            if generate_coverage_plot(f, cov_path):
                result.plots.append(cov_path)

    return result, template_meta


# ── Single job (one record) ──────────────────────────
def _run_one_job(
    name: str,
    seq: str,
    out_dir: str,
    pair_mode: str,
    use_env: bool,
    use_filter: bool,
    host: str,
    ua: str,
    pair_strategy: str,
    local_rcsb_database: Optional[str],
    fetch_templates: bool = True,
    generate_plots: bool = True,
    templates_out: Optional[dict] = None,
) -> SeqResult:
    """Submit one sequence record and lay out results in ``out_dir/<name>/``.

    Multi-chain complexes (``':'`` separated) submit each chain as a
    separate record (the ColabFold server pairs across records); returned
    chain sections are merged into the whole-complex a3m.
    """
    chains = seq.split(":") if ":" in seq else [seq]
    job_dir = os.path.join(out_dir, name)
    os.makedirs(job_dir, exist_ok=True)
    tmp = tempfile.mkdtemp(dir=out_dir, prefix=".tmp_")
    try:
        a3m_files: list[str] = []
        Ms: list[int] = []
        paired_had_hits = False
        unpaired_had_hits = False

        # ── paired part ────────────────────────────────
        if pair_mode in ("paired", "paired+unpaired"):
            files, Ms, paired_had_hits = run_paired(
                chains, tmp, job_dir, use_env, pair_strategy, host, ua
            )
            a3m_files.extend(files)
        else:
            # Mode not requested: still create paired/ with query-only files
            files, Ms, _ = run_paired(
                chains,
                tmp,
                job_dir,
                use_env,
                pair_strategy,
                host,
                ua,
                active=False,
            )
            a3m_files.extend(files)

        # ── unpaired part ──────────────────────────────
        if pair_mode in ("unpaired", "paired+unpaired"):
            tar_name = (
                "out_unpaired.tar.gz"
                if pair_mode == "paired+unpaired"
                else "out.tar.gz"
            )
            files, Ms, unpaired_had_hits = run_unpaired(
                chains,
                tmp,
                job_dir,
                use_env,
                use_filter,
                host,
                ua,
                tar_name=tar_name,
            )
            a3m_files.extend(files)
        else:
            # Mode not requested: still create unpaired/ with query-only files
            files, _Ms, _ = run_unpaired(
                chains,
                tmp,
                job_dir,
                use_env,
                use_filter,
                host,
                ua,
                active=False,
            )
            a3m_files.extend(files)

        result, template_meta = _postprocess_job(
            name=name,
            seq=seq,
            out_dir=out_dir,
            job_dir=job_dir,
            tmp=tmp,
            a3m_files=a3m_files,
            Ms=Ms,
            paired_had_hits=paired_had_hits,
            unpaired_had_hits=unpaired_had_hits,
            host=host,
            ua=ua,
            local_rcsb_database=local_rcsb_database,
            fetch_templates=fetch_templates,
            generate_plots=generate_plots,
        )
        if templates_out is not None and template_meta:
            templates_out.update(template_meta)
        return result
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def run_search(
    named_seqs: list[tuple[str, str]],
    out_dir: str,
    pair_mode: str = "unpaired",
    use_env: bool = True,
    use_filter: bool = True,
    host: str = DEFAULT_HOST,
    ua: str = DEFAULT_UA,
    pair_strategy: str = "greedy",
    local_rcsb_database: Optional[str] = None,
    fetch_templates: bool = True,
    generate_plots: bool = True,
) -> SearchResult:
    """Call the MMseqs2 API and return structured search results.

    Parameters
    ----------
    named_seqs : [(name, seq), ...]
        Protein sequences. Each record is an independent job:
        - single chain: the sequence itself;
        - multi-chain complex: chains separated by ``':'`` (ColabFold
          convention, e.g. ``"AAA:BBB"``). On submission each chain becomes
          a record (>101, >102, ...), paired server-side, and the result is
          merged into one a3m for the complex.
        Multiple records are not paired with each other (independent searches).
    out_dir : str
        Output directory.
    pair_mode : str
        ``"unpaired"`` / ``"paired"`` / ``"paired+unpaired"``.
    use_env : bool
        Whether to use the environmental database (default True).
    use_filter : bool
        Whether to filter the MSA (default True).
    host : str
        MMseqs2 server address.
    ua : str
        User-Agent.
    pair_strategy : str
        ``"greedy"`` (fast) or ``"complete"`` (full).
    local_rcsb_database : str, optional
        Root of a local RCSB mirror (divided PDB layout, e.g.
        ``/mnt/data/public/RCSB``). When given, template structures are read
        locally instead of downloaded from RCSB.
    fetch_templates : bool
        Whether to fetch template structures (RCSB download or local mirror
        read), default True. When False, only the server-returned
        ``pdb70.m8`` (raw + split per chain) is kept; no ``templates/``
        directory is produced.
    generate_plots : bool
        Whether to generate sequence logo and coverage plots, default True.
    """
    os.makedirs(out_dir, exist_ok=True)

    per_seq_result: dict[str, SeqResult] = {}
    templates: dict = {}
    for name, seq in named_seqs:
        print(
            f"[->] job {name}: {seq.count(':') + 1} chain(s)",
            file=sys.stderr,
        )
        per_seq_result[name] = _run_one_job(
            name,
            seq,
            out_dir,
            pair_mode=pair_mode,
            use_env=use_env,
            use_filter=use_filter,
            host=host,
            ua=ua,
            pair_strategy=pair_strategy,
            local_rcsb_database=local_rcsb_database,
            fetch_templates=fetch_templates,
            generate_plots=generate_plots,
            templates_out=templates,
        )
    return SearchResult(
        per_seq=per_seq_result,
        merged="",
        templates=templates or None,
    )


def process_downloaded_ticket(
    ticket_id: str,
    name: str,
    chains: list[str],
    out_dir: str,
    mode_kind: str = "unpaired",
    use_env: bool = True,
    host: str = DEFAULT_HOST,
    ua: str = DEFAULT_UA,
    start_index: int = 101,
    local_rcsb_database: Optional[str] = None,
    fetch_templates: bool = True,
    generate_plots: bool = True,
) -> SeqResult:
    """Download a completed ticket and run its post-processing.

    Downloads the ticket result archive, then performs the exact
    paired/unpaired layout, template handling and optional plotting into
    ``out_dir/<name>/``.

    Parameters
    ----------
    ticket_id : str
        Completed MMseqs2 ticket ID.
    name : str
        Sequence/output record name (creates ``out_dir/<name>/``).
    chains : list[str]
        Chain sequences that were submitted for this ticket.
    out_dir : str
        Root output directory.
    mode_kind : str
        ``"unpaired"`` (ticket/msa) or ``"paired"`` (ticket/pair).
    use_env : bool
        Whether the unpaired job used the environmental database.
    host : str
        MMseqs2 server address.
    ua : str
        User-Agent.
    start_index : int
        Submission start index used for the chains (default 101).
    local_rcsb_database : str, optional
        Local RCSB mirror root.
    fetch_templates : bool
        Whether to fetch template structures.
    generate_plots : bool
        Whether to generate sequence logo and coverage plots.

    Returns
    -------
    SeqResult
        Files, plots and template metadata for the processed ticket.
    """
    if mode_kind not in ("unpaired", "paired"):
        raise ValueError(
            f"Unknown mode_kind {mode_kind!r}; expected 'unpaired' or 'paired'"
        )
    if isinstance(chains, str):
        chains = chains.split(":")
    chains = list(chains)
    if not chains:
        raise ValueError("chains must contain at least one sequence")

    os.makedirs(out_dir, exist_ok=True)
    job_dir = os.path.join(out_dir, name)
    os.makedirs(job_dir, exist_ok=True)
    tmp = tempfile.mkdtemp(dir=out_dir, prefix=".tmp_")
    try:
        tar_path = os.path.join(tmp, "ticket_download.tar.gz")
        _call_download_ticket(ticket_id, tar_path, host=host, ua=ua)

        a3m_files: list[str] = []
        paired_had_hits = False
        unpaired_had_hits = False
        if mode_kind == "paired":
            files, paired_had_hits = process_paired_tar(
                tar_path, chains, tmp, job_dir
            )
            a3m_files.extend(files)
        else:
            files, unpaired_had_hits = process_unpaired_tar(
                tar_path, chains, tmp, job_dir, use_env
            )
            a3m_files.extend(files)

        Ms = list(range(start_index, start_index + len(chains)))
        result, _template_meta = _postprocess_job(
            name=name,
            seq=":".join(chains),
            out_dir=out_dir,
            job_dir=job_dir,
            tmp=tmp,
            a3m_files=a3m_files,
            Ms=Ms,
            paired_had_hits=paired_had_hits,
            unpaired_had_hits=unpaired_had_hits,
            host=host,
            ua=ua,
            local_rcsb_database=local_rcsb_database,
            fetch_templates=fetch_templates,
            generate_plots=generate_plots,
        )
        return result
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
