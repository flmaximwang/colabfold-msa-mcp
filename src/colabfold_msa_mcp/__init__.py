"""ColabFold MSA core library.

Standalone port of the ColabFold MMseqs2 client: HTTP transport, ticket
lifecycle, FASTA/A3M handling, paired/unpaired layout, template handling,
visualization and the end-to-end search pipeline. It is fully
self-contained and never writes diagnostics to stdout.
"""

__version__ = "0.1.0"

from .api import (
    download_ticket,
    poll_ticket,
    resolve_endpoint_and_mode,
    submit_ticket,
)
from .http import DEFAULT_HOST, DEFAULT_UA
from .io import (
    inspect_a3m,
    merge_a3m,
    parse_fasta,
    parse_sequence_input,
    validate,
)
from .paired import process_paired_tar, run_paired
from .pipeline import (
    SearchResult,
    SeqResult,
    process_downloaded_ticket,
    run_search,
)
from .unpaired import process_unpaired_tar, run_unpaired
from .viz import (
    generate_coverage_plot,
    generate_logo,
    plot_msa_coverage,
    read_a3m_alignment,
)

__all__ = [
    "__version__",
    # http
    "DEFAULT_HOST",
    "DEFAULT_UA",
    # api
    "resolve_endpoint_and_mode",
    "submit_ticket",
    "poll_ticket",
    "download_ticket",
    # io
    "parse_fasta",
    "validate",
    "merge_a3m",
    "parse_sequence_input",
    "inspect_a3m",
    # paired / unpaired
    "run_paired",
    "process_paired_tar",
    "run_unpaired",
    "process_unpaired_tar",
    # pipeline
    "SeqResult",
    "SearchResult",
    "run_search",
    "process_downloaded_ticket",
    # viz
    "read_a3m_alignment",
    "plot_msa_coverage",
    "generate_logo",
    "generate_coverage_plot",
]
