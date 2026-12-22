"""MSA visualization helpers (headless matplotlib + biotite).

All plotting uses the ``Agg`` backend so the module is safe inside a
stdlib-transport MCP server. Includes inlined A3M alignment reading and
MSA coverage plotting helpers.
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from biotite.sequence import LetterAlphabet, ProteinSequence
from biotite.sequence.align import Alignment
from biotite.sequence.graphics import get_color_scheme, plot_sequence_logo
from biotite.sequence.profile import SequenceProfile


def read_a3m_alignment(a3m_path: str) -> Alignment:
    """Read an A3M file into a biotite ``Alignment``.

    Lowercase letters mark insertions and are stripped so that all
    sequences share the same alignment column length.
    """
    sequences: list[str] = []
    with open(a3m_path) as f:
        for line in f:
            if line.startswith(">"):
                continue
            cleaned_seq = "".join(c for c in line.strip() if not c.islower())
            if not cleaned_seq:
                continue
            sequences.append(cleaned_seq)
    if not sequences:
        raise ValueError(f"No sequences found in A3M file: {a3m_path}")
    traces = Alignment.trace_from_strings(sequences)
    # Clear all "-" gaps for biotite ProteinSequence
    protein_seqs = [
        ProteinSequence(seq.replace("-", "")) for seq in sequences
    ]
    return Alignment(protein_seqs, traces)


def plot_msa_coverage(
    msa: Alignment,
    part_lengths: list[int] | None = None,
    sort_lines: bool = True,
    figsize=(8, 5),
    dpi=100,
):
    """Visualize the coverage of a multiple sequence alignment (MSA).

    Parameters
    ----------
    msa : Alignment
        Biotite Alignment object containing the MSA data.
    part_lengths : list of int, optional
        Lengths of each chain segment in the MSA. Sometimes the query is
        merged from multiple chains; this list indicates each chain's length.
    sort_lines : bool
        Whether to sort sequences by similarity to the query sequence.
    figsize : tuple
        Canvas size in inches.
    dpi : int
        Dots per inch for the output figure.
    """
    msa_seqs = list(map(str, msa.get_gapped_sequences()))
    if not msa_seqs:
        raise ValueError("MSA contains no sequences")
    if not part_lengths:
        part_lengths = [len(msa_seqs[0])]
    Ls = part_lengths

    # Query sequence
    seq = msa_seqs.pop(0)
    seq = np.array(list(seq))
    msa_seqs = np.array([list(s) for s in msa_seqs])

    # Cumulative chain lengths
    Ln = np.cumsum([0] + Ls)
    N = msa_seqs.shape[0]

    # Process MSA data
    gap = msa_seqs != "-"  # non-gap positions
    qid = msa_seqs == seq  # positions matching the query

    # Chain-level coverage
    gapid = np.stack(
        [gap[:, Ln[i] : Ln[i + 1]].max(-1) for i in range(len(Ls))], -1
    )

    # Organize plot data
    lines = []
    Nn = []
    for g in np.unique(gapid, axis=0):
        i = np.where((gapid == g).all(axis=-1))
        qid_ = qid[i]
        gap_ = gap[i]

        # Sequence similarity
        seqid = (
            np.stack(
                [qid_[:, Ln[i] : Ln[i + 1]].mean(-1) for i in range(len(Ls))],
                -1,
            ).sum(-1)
            / (g.sum(-1) + 1e-8)
        )

        # Non-gap data
        non_gaps = gap_.astype(float)
        non_gaps[non_gaps == 0] = np.nan

        # Sorting
        if sort_lines:
            lines_ = (
                non_gaps[seqid.argsort()] * seqid[seqid.argsort(), None]
            )
        else:
            lines_ = non_gaps[::-1] * seqid[::-1, None]

        Nn.append(len(lines_))
        lines.append(lines_)

    # Merge data
    Nn = np.cumsum(np.append(0, Nn))
    lines = np.concatenate(lines, 0)

    # Draw figure
    plt.figure(figsize=figsize, dpi=dpi)
    plt.title("Sequence coverage")
    plt.imshow(
        lines,
        interpolation="nearest",
        aspect="auto",
        cmap="rainbow_r",
        vmin=0,
        vmax=1,
        origin="lower",
        extent=(0, lines.shape[1], 0, lines.shape[0]),
    )

    # Chain separators
    for i in Ln[1:-1]:
        plt.plot([i, i], [0, lines.shape[0]], color="black")
    # Sequence group separators
    for j in Nn[1:-1]:
        plt.plot([0, lines.shape[1]], [j, j], color="black")

    # Coverage curve
    plt.plot((np.isnan(lines) == False).sum(0), color="black")  # noqa: E712
    plt.xlim(0, lines.shape[1])
    plt.ylim(0, lines.shape[0])
    plt.colorbar(label="Sequence identity to query")
    plt.xlabel("Positions")
    plt.ylabel("Sequences")


def generate_logo(
    a3m_path: str,
    out_path: str,
    cols_per_row: int = 50,
    tick_every: int = 10,
    row_height: float = 2.5,
    row_width: float = 18,
) -> str:
    """Generate a multi-row sequence logo image from an A3M file.

    Each row shows ``cols_per_row`` positions with a tick every
    ``tick_every`` positions.

    Returns
    -------
    str
        Logo image path on success, empty string on failure.
    """
    fig = None
    try:
        alignment = read_a3m_alignment(a3m_path)
        profile = SequenceProfile.from_alignment(alignment)
        # Add gap column so gap-only positions display as '-' in the logo
        orig_alph = list(profile.alphabet)
        alph_with_gap = LetterAlphabet(orig_alph + ["-"])
        n_aa = len(orig_alph)
        sym_with_gap = np.zeros(
            (profile.symbols.shape[0], n_aa + 1), dtype=int
        )
        sym_with_gap[:, :n_aa] = profile.symbols
        sym_with_gap[:, n_aa] = profile.gaps
        gap_color = "#aaaaaa"
        colors = list(get_color_scheme("flower", profile.alphabet)) + [
            gap_color
        ]
        profile = SequenceProfile(
            sym_with_gap, np.zeros_like(profile.gaps), alph_with_gap
        )
        total_pos = profile.symbols.shape[0]
        nrows = max(1, (total_pos + cols_per_row - 1) // cols_per_row)

        fig, axes = plt.subplots(
            nrows, 1, figsize=(row_width, nrows * row_height), squeeze=False
        )
        for i in range(nrows):
            ax = axes[i, 0]
            start = i * cols_per_row
            end = min(start + cols_per_row, total_pos)
            chunk = profile[start:end]
            n_actual = end - start
            if n_actual < cols_per_row:
                pad_width = cols_per_row - n_actual
                pad_sym = np.zeros((pad_width, chunk.symbols.shape[1]))
                padded_sym = np.vstack([chunk.symbols, pad_sym])
                pad_gaps = np.zeros(pad_width, dtype=chunk.gaps.dtype)
                padded_gaps = np.concatenate([chunk.gaps, pad_gaps])
                chunk = SequenceProfile(
                    padded_sym, padded_gaps, chunk.alphabet
                )
            # Padding columns have zero symbol counts; silence the resulting
            # 0/0 frequency warning from plot_sequence_logo.
            with np.errstate(divide="ignore", invalid="ignore"):
                plot_sequence_logo(ax, chunk, scheme=colors)

            # x-axis: tick every tick_every positions, label = global position
            ticks_all = list(range(tick_every, cols_per_row + 1, tick_every))
            ticks, labels = [], []
            for t in ticks_all:
                pos = start + t
                if pos <= total_pos:
                    ticks.append(t)
                    labels.append(str(pos))
            ax.set_xticks(ticks)
            ax.set_xticklabels(labels, fontsize=6)

            if i < nrows - 1:
                ax.set_xlabel("")

        plt.tight_layout()
        out_dir = os.path.dirname(os.path.abspath(out_path))
        os.makedirs(out_dir, exist_ok=True)
        fig.savefig(out_path, dpi=150, bbox_inches="tight")
        return out_path
    except Exception as e:
        print(f"  [!] logo generation failed: {e}", file=sys.stderr)
        return ""
    finally:
        if fig is not None:
            plt.close(fig)


def generate_coverage_plot(a3m_path: str, out_path: str) -> str:
    """Generate a coverage heatmap image from an A3M file.

    Returns
    -------
    str
        Image path on success, empty string on failure.
    """
    try:
        alignment = read_a3m_alignment(a3m_path)
        plot_msa_coverage(alignment)
        fig = plt.gcf()
        out_dir = os.path.dirname(os.path.abspath(out_path))
        os.makedirs(out_dir, exist_ok=True)
        fig.savefig(out_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        return out_path
    except Exception as e:
        print(f"  [!] coverage plot generation failed: {e}", file=sys.stderr)
        try:
            plt.close(plt.gcf())
        except Exception:
            pass
        return ""
