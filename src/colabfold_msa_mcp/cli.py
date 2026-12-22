"""Standalone ``colabfold-msa`` command-line interface.

Drop-in CLI for the ColabFold MMseqs2 MSA search pipeline. Progress and
summaries are written to stderr so stdout stays clean for shell pipelines;
argparse ``--help`` is written to stdout as usual.
"""

import argparse
import sys

from .http import DEFAULT_HOST
from .io import parse_sequence_input, validate
from .pipeline import run_search


def build_parser() -> argparse.ArgumentParser:
    """Build the argparse parser for the ``colabfold-msa`` CLI."""
    parser = argparse.ArgumentParser(
        prog="colabfold-msa",
        description=(
            "Call the ColabFold MMseqs2 API to generate protein MSAs (A3M), "
            "templates, and optional logo/coverage plots."
        ),
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        help=(
            "Input: FASTA file path, inline FASTA text (starting with '>'), "
            "or a raw sequence string (single chain or ':'-separated complex)"
        ),
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output directory",
    )
    parser.add_argument(
        "--pair-mode",
        default="unpaired",
        choices=["unpaired", "paired", "paired+unpaired"],
        help="MSA pairing mode (default: unpaired)",
    )
    parser.add_argument(
        "--no-env",
        action="store_true",
        help="Do not use the environmental database",
    )
    parser.add_argument(
        "--no-filter",
        action="store_true",
        help="Do not filter the MSA",
    )
    parser.add_argument(
        "--pair-strategy",
        default="greedy",
        choices=["greedy", "complete"],
        help="Pairing strategy (default: greedy)",
    )
    parser.add_argument(
        "--local-rcsb-database",
        default=None,
        metavar="DIR",
        help=(
            "Local RCSB mirror root (divided PDB layout, e.g. "
            "/mnt/data/public/RCSB). When given, template structures are read "
            "locally instead of downloaded from RCSB"
        ),
    )
    parser.add_argument(
        "--fetch-templates",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "Whether to fetch template structures (RCSB download or local "
            "mirror read; default: %(default)s). Use --no-fetch-templates to "
            "keep only pdb70.m8 and skip templates/"
        ),
    )
    parser.add_argument(
        "--plots",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "Whether to generate sequence logo and coverage plots "
            "(default: %(default)s)"
        ),
    )
    parser.add_argument(
        "--host",
        default=DEFAULT_HOST,
        help="API server base URL (default: %(default)s)",
    )
    parser.add_argument(
        "--debug",
        action="store_true",
        help="Print debug information to stderr",
    )
    return parser


def main(argv: list[str] | None = None) -> None:
    """Run the ``colabfold-msa`` CLI."""
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        named_seqs = parse_sequence_input(args.input)
        if not named_seqs:
            raise ValueError("No sequences found in input")
        validate(named_seqs)
        for name, seq in named_seqs:
            chains = seq.split(":") if ":" in seq else [seq]
            if any(not chain for chain in chains):
                raise ValueError(
                    f"Sequence '{name}' contains an empty chain; check ':' "
                    "placement"
                )
    except (ValueError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        raise SystemExit(1)

    print(
        f"[->] read {len(named_seqs)} sequence record(s); host={args.host}",
        file=sys.stderr,
    )
    if args.debug:
        print(
            f"[debug] pair_mode={args.pair_mode} use_env={not args.no_env} "
            f"use_filter={not args.no_filter} pair_strategy={args.pair_strategy} "
            f"fetch_templates={args.fetch_templates} generate_plots={args.plots} "
            f"local_rcsb_database={args.local_rcsb_database}",
            file=sys.stderr,
        )

    result = run_search(
        named_seqs=named_seqs,
        out_dir=args.output,
        pair_mode=args.pair_mode,
        use_env=not args.no_env,
        use_filter=not args.no_filter,
        host=args.host,
        pair_strategy=args.pair_strategy,
        local_rcsb_database=args.local_rcsb_database,
        fetch_templates=args.fetch_templates,
        generate_plots=args.plots,
    )

    print("\n[ok] done!", file=sys.stderr)
    for name, seq_result in result.per_seq.items():
        print(f"  sequence: {name}", file=sys.stderr)
        for f in seq_result.files:
            print(f"    A3M: {f}", file=sys.stderr)
        for p in seq_result.plots:
            print(f"    plot: {p}", file=sys.stderr)
        if seq_result.m8_files:
            print(
                f"    template hits (m8): {len(seq_result.m8_files)} file(s)",
                file=sys.stderr,
            )
        if seq_result.template_files:
            print(
                f"    template structures: {len(seq_result.template_files)} file(s)",
                file=sys.stderr,
            )
    if result.templates:
        total = 0
        for entry in result.templates.values():
            if isinstance(entry, dict):
                total += int(entry.get("hit_count", 0))
            else:
                total += len(entry)
        print(f"  templates: {total} hit(s)", file=sys.stderr)


if __name__ == "__main__":
    main()
