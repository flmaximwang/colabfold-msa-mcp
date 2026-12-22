"""Offline tests for paired/unpaired layout, templates, plots, and tickets."""

import gzip
import io
import tarfile
from pathlib import Path

import pytest

from colabfold_msa_mcp import paired as paired_mod
from colabfold_msa_mcp import pipeline
from colabfold_msa_mcp import unpaired as unpaired_mod
from colabfold_msa_mcp.pipeline import process_downloaded_ticket, run_search

CHAIN_A = "MKT"
CHAIN_B = "ACD"

PAIRED_TAR = {
    "pair.a3m": (
        ">101\nMKT\n>|uniref|hit1\nMKT\n"
        ">102\nACD\n>|uniref|hit2\nACD\n"
    ),
}

UNPAIRED_TAR = {
    "uniref.a3m": (
        ">101\nMKT\n>|uniref|hit1\nMKT\n"
        ">102\nACD\n>|uniref|hit2\nACD\n"
    ),
}

SINGLE_UNPAIRED_TAR = {
    "uniref.a3m": ">101\nMKT\n>|uniref|hit1\nMKT\n",
}

SINGLE_PAIRED_TAR = {
    "pair.a3m": ">101\nMKT\n>|uniref|hit1\nMKT\n",
}

PDB70_MULTI = (
    "101\t1abc_A\t1.0\t0.5\t10\t5\t1\t2\t3\t4\t5\t6\n"
    "102\t2def_A\t1.0\t0.5\t10\t5\t1\t2\t3\t4\t5\t6\n"
)

PDB70_SINGLE = "101\t1abc_A\t1.0\t0.5\t10\t5\t1\t2\t3\t4\t5\t6\n"


def _fake_tar_gz(path, files):
    """Write a tar.gz archive containing ``{name: content}``."""
    with tarfile.open(path, "w:gz") as tar:
        for name, content in files.items():
            data = content.encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))


def _make_submitter(tar_files):
    def _submit_and_download(
        seqs, out_dir, endpoint, mode, host, ua, tar_name="out.tar.gz"
    ):
        path = str(Path(out_dir) / tar_name)
        _fake_tar_gz(path, tar_files)
        return path, list(range(101, 101 + len(seqs)))

    return _submit_and_download


@pytest.fixture
def mock_pair(monkeypatch):
    monkeypatch.setattr(
        paired_mod, "_submit_and_download", _make_submitter(PAIRED_TAR)
    )


@pytest.fixture
def mock_unpaired(monkeypatch):
    monkeypatch.setattr(
        unpaired_mod, "_submit_and_download", _make_submitter(UNPAIRED_TAR)
    )


def _has_tail(path: str, directory: str, name: str) -> bool:
    parts = Path(path).parts
    return len(parts) >= 2 and parts[-2:] == (directory, name)


# ── paired + unpaired layout ─────────────────────────
class TestLayoutPairedPlusUnpaired:
    def test_separate_mode_dirs_and_content(
        self, tmp_path, mock_pair, mock_unpaired
    ):
        result = run_search(
            [("complex", f"{CHAIN_A}:{CHAIN_B}")],
            str(tmp_path),
            pair_mode="paired+unpaired",
            use_env=False,
            use_filter=False,
            host="mock",
            ua="mock",
            fetch_templates=False,
            generate_plots=False,
        )
        base = tmp_path / "complex"

        # Per-chain split files
        assert (base / "unpaired" / "unpaired_0.a3m").is_file()
        assert (base / "unpaired" / "unpaired_1.a3m").is_file()
        assert (base / "paired" / "paired_0.a3m").is_file()
        assert (base / "paired" / "paired_1.a3m").is_file()

        # Raw server file preserved verbatim
        assert (base / "unpaired" / "uniref.a3m").is_file()
        assert (base / "unpaired" / "uniref.a3m").read_text() == UNPAIRED_TAR[
            "uniref.a3m"
        ]

        # No padded unpaired merge and no top-level merged.a3m
        assert not (base / "unpaired" / "unpaired.a3m").exists()
        assert not (base / "merged.a3m").exists()

        # Paired retains the whole-complex merged version
        assert (base / "paired" / "paired.a3m").is_file()

        # Per-chain contents are not padded
        assert (base / "unpaired" / "unpaired_0.a3m").read_text() == (
            ">101\nMKT\n>|uniref|hit1\nMKT\n"
        )
        assert (base / "unpaired" / "unpaired_1.a3m").read_text() == (
            ">102\nACD\n>|uniref|hit2\nACD\n"
        )
        assert (base / "paired" / "paired_0.a3m").read_text() == (
            ">101\nMKT\n>|uniref|hit1\nMKT\n"
        )
        assert (base / "paired" / "paired_1.a3m").read_text() == (
            ">102\nACD\n>|uniref|hit2\nACD\n"
        )

        # Result metadata lists split and merged files from both mode dirs
        files = result.per_seq["complex"].files
        assert any(_has_tail(f, "unpaired", "unpaired_0.a3m") for f in files)
        assert any(_has_tail(f, "unpaired", "unpaired_1.a3m") for f in files)
        assert any(_has_tail(f, "paired", "paired.a3m") for f in files)
        assert any(_has_tail(f, "paired", "paired_0.a3m") for f in files)
        assert any(_has_tail(f, "paired", "paired_1.a3m") for f in files)
        assert result.per_seq["complex"].plots == []
        assert result.templates is None


# ── single modes and fallbacks ───────────────────────
class TestLayoutSingleModes:
    def test_unpaired_only_with_query_only_paired_fallback(
        self, tmp_path, mock_unpaired
    ):
        result = run_search(
            [("complex", f"{CHAIN_A}:{CHAIN_B}")],
            str(tmp_path),
            pair_mode="unpaired",
            use_env=False,
            use_filter=False,
            host="mock",
            ua="mock",
            fetch_templates=False,
            generate_plots=True,
        )
        base = tmp_path / "complex"
        assert (base / "unpaired" / "unpaired_0.a3m").is_file()
        assert (base / "unpaired" / "unpaired_1.a3m").is_file()
        assert (base / "unpaired" / "logo_0.png").is_file()
        assert (base / "unpaired" / "coverage_0.png").is_file()

        # Unrequested paired dir exists with query-only fallback files
        assert (base / "paired" / "paired.a3m").is_file()
        assert (base / "paired" / "paired_0.a3m").read_text() == ">101\nMKT\n"
        assert (base / "paired" / "paired_1.a3m").read_text() == ">102\nACD\n"
        # No plots for the unrequested/fallback mode
        assert not (base / "paired" / "logo.png").exists()
        assert not (base / "paired" / "logo_0.png").exists()
        assert not (base / "paired" / "coverage_0.png").exists()
        assert result.per_seq["complex"].plots

    def test_paired_only_with_query_only_unpaired_fallback(
        self, tmp_path, mock_pair
    ):
        result = run_search(
            [("complex", f"{CHAIN_A}:{CHAIN_B}")],
            str(tmp_path),
            pair_mode="paired",
            use_env=False,
            use_filter=False,
            host="mock",
            ua="mock",
            fetch_templates=False,
            generate_plots=True,
        )
        base = tmp_path / "complex"
        assert (base / "paired" / "paired.a3m").is_file()
        assert (base / "paired" / "paired_0.a3m").is_file()
        assert (base / "paired" / "paired_1.a3m").is_file()
        assert (base / "paired" / "logo.png").is_file()
        assert (base / "paired" / "logo_0.png").is_file()

        # Unrequested unpaired dir exists with query-only fallback files
        assert (base / "unpaired" / "unpaired_0.a3m").read_text() == (
            ">101\nMKT\n"
        )
        assert (base / "unpaired" / "unpaired_1.a3m").read_text() == (
            ">102\nACD\n"
        )
        assert not (base / "unpaired" / "logo_0.png").exists()
        assert not (base / "unpaired" / "coverage_0.png").exists()
        assert result.per_seq["complex"].plots


class TestSingleChainNoSuffix:
    def test_single_chain_unpaired_no_suffix(self, tmp_path, monkeypatch):
        monkeypatch.setattr(
            unpaired_mod,
            "_submit_and_download",
            _make_submitter(SINGLE_UNPAIRED_TAR),
        )
        result = run_search(
            [("prot", CHAIN_A)],
            str(tmp_path),
            pair_mode="unpaired",
            use_env=False,
            use_filter=False,
            host="mock",
            ua="mock",
            fetch_templates=False,
            generate_plots=True,
        )
        base = tmp_path / "prot"
        assert (base / "unpaired" / "unpaired.a3m").is_file()
        assert not (base / "unpaired" / "unpaired_0.a3m").exists()
        assert (base / "unpaired" / "logo.png").is_file()
        assert (base / "unpaired" / "coverage.png").is_file()
        assert not (base / "unpaired" / "logo_0.png").exists()
        assert not (base / "unpaired" / "coverage_0.png").exists()
        assert any(
            _has_tail(f, "unpaired", "unpaired.a3m")
            for f in result.per_seq["prot"].files
        )

    def test_single_chain_paired_no_suffix(self, tmp_path, monkeypatch):
        monkeypatch.setattr(
            paired_mod,
            "_submit_and_download",
            _make_submitter(SINGLE_PAIRED_TAR),
        )
        result = run_search(
            [("prot", CHAIN_A)],
            str(tmp_path),
            pair_mode="paired",
            use_env=False,
            use_filter=False,
            host="mock",
            ua="mock",
            fetch_templates=False,
            generate_plots=True,
        )
        base = tmp_path / "prot"
        assert (base / "paired" / "paired.a3m").is_file()
        assert not (base / "paired" / "paired_0.a3m").exists()
        assert (base / "paired" / "logo.png").is_file()
        assert (base / "paired" / "coverage.png").is_file()
        assert not (base / "paired" / "logo_0.png").exists()
        assert not (base / "paired" / "coverage_0.png").exists()
        assert result.per_seq["prot"].plots


class TestGeneratePlotsToggle:
    def test_generate_plots_true_vs_false(self, tmp_path, monkeypatch):
        monkeypatch.setattr(
            unpaired_mod,
            "_submit_and_download",
            _make_submitter(SINGLE_UNPAIRED_TAR),
        )

        with_plots = tmp_path / "with_plots"
        result_on = run_search(
            [("prot", CHAIN_A)],
            str(with_plots),
            pair_mode="unpaired",
            use_env=False,
            use_filter=False,
            host="mock",
            ua="mock",
            fetch_templates=False,
            generate_plots=True,
        )
        plot_names = {
            p.name for p in (with_plots / "prot").rglob("*.png")
        }
        assert "logo.png" in plot_names
        assert "coverage.png" in plot_names
        assert result_on.per_seq["prot"].plots

        without_plots = tmp_path / "without_plots"
        result_off = run_search(
            [("prot", CHAIN_A)],
            str(without_plots),
            pair_mode="unpaired",
            use_env=False,
            use_filter=False,
            host="mock",
            ua="mock",
            fetch_templates=False,
            generate_plots=False,
        )
        assert list((without_plots / "prot").rglob("*.png")) == []
        assert result_off.per_seq["prot"].plots == []


# ── templates ────────────────────────────────────────
class TestTemplatesPerChain:
    def test_pdb70_split_by_chain(self, tmp_path, monkeypatch):
        tar_files = dict(UNPAIRED_TAR)
        tar_files["pdb70.m8"] = PDB70_MULTI
        monkeypatch.setattr(
            unpaired_mod,
            "_submit_and_download",
            _make_submitter(tar_files),
        )
        result = run_search(
            [("complex", f"{CHAIN_A}:{CHAIN_B}")],
            str(tmp_path),
            pair_mode="unpaired",
            use_env=False,
            use_filter=False,
            host="mock",
            ua="mock",
            fetch_templates=False,
            generate_plots=False,
        )
        base = tmp_path / "complex"
        unpaired_dir = base / "unpaired"

        # Raw pdb70.m8 preserved and per-chain files split
        assert (unpaired_dir / "pdb70.m8").is_file()
        raw_text = (unpaired_dir / "pdb70.m8").read_text()
        assert "101\t" in raw_text and "102\t" in raw_text
        assert (unpaired_dir / "pdb70_0.m8").is_file()
        assert (unpaired_dir / "pdb70_1.m8").is_file()
        assert "101\t" in (unpaired_dir / "pdb70_0.m8").read_text()
        assert "102\t" in (unpaired_dir / "pdb70_1.m8").read_text()
        assert not (base / "pdb70.m8").exists()

        seq_result = result.per_seq["complex"]
        assert len(seq_result.m8_files) == 3
        assert any(_has_tail(p, "unpaired", "pdb70.m8") for p in seq_result.m8_files)
        assert any(_has_tail(p, "unpaired", "pdb70_0.m8") for p in seq_result.m8_files)
        assert any(_has_tail(p, "unpaired", "pdb70_1.m8") for p in seq_result.m8_files)
        assert seq_result.template_files == []
        assert result.templates is not None
        assert result.templates["complex"]["hit_count"] == 2

    def test_pdb70_single_chain_no_suffix(self, tmp_path, monkeypatch):
        tar_files = dict(SINGLE_UNPAIRED_TAR)
        tar_files["pdb70.m8"] = PDB70_SINGLE
        monkeypatch.setattr(
            unpaired_mod,
            "_submit_and_download",
            _make_submitter(tar_files),
        )
        run_search(
            [("prot", CHAIN_A)],
            str(tmp_path),
            pair_mode="unpaired",
            use_env=False,
            use_filter=False,
            host="mock",
            ua="mock",
            fetch_templates=False,
            generate_plots=False,
        )
        unpaired_dir = tmp_path / "prot" / "unpaired"
        assert (unpaired_dir / "pdb70.m8").is_file()
        assert not (unpaired_dir / "pdb70_0.m8").exists()

    def test_fetch_templates_false_preserves_m8_without_templates_dir(
        self, tmp_path, monkeypatch
    ):
        tar_files = dict(UNPAIRED_TAR)
        tar_files["pdb70.m8"] = PDB70_MULTI
        monkeypatch.setattr(
            unpaired_mod,
            "_submit_and_download",
            _make_submitter(tar_files),
        )
        result = run_search(
            [("complex", f"{CHAIN_A}:{CHAIN_B}")],
            str(tmp_path),
            pair_mode="unpaired",
            use_env=False,
            use_filter=False,
            host="mock",
            ua="mock",
            fetch_templates=False,
            generate_plots=False,
        )
        unpaired_dir = tmp_path / "complex" / "unpaired"
        assert (unpaired_dir / "pdb70.m8").is_file()
        assert not (unpaired_dir / "templates").exists()
        assert result.per_seq["complex"].template_files == []
        assert result.per_seq["complex"].m8_files

    def test_local_rcsb_database_extracts_chain_split_cifs(
        self, tmp_path, monkeypatch
    ):
        pdb_text = (
            "ATOM      1  CA  MET A   1      11.000  13.000  15.000  1.00  0.00           C\n"
            "ATOM      2  CA  ALA A   2      12.000  13.000  15.000  1.00  0.00           C\n"
            "ATOM      3  CA  GLY B   1      13.000  13.000  15.000  1.00  0.00           C\n"
            "END\n"
        )
        mirror = tmp_path / "mirror"
        (mirror / "ab").mkdir(parents=True)
        with gzip.open(
            mirror / "ab" / "pdb1abc.ent.gz", "wt", encoding="utf-8"
        ) as fh:
            fh.write(pdb_text)

        tar_files = dict(UNPAIRED_TAR)
        tar_files["pdb70.m8"] = (
            "101\t1abc_A\t1.0\t0.5\t10\t5\t1\t2\t3\t4\t5\t6\n"
            "102\t1abc_B\t1.0\t0.5\t10\t5\t1\t2\t3\t4\t5\t6\n"
        )
        monkeypatch.setattr(
            unpaired_mod,
            "_submit_and_download",
            _make_submitter(tar_files),
        )
        result = run_search(
            [("complex", f"{CHAIN_A}:{CHAIN_B}")],
            str(tmp_path),
            pair_mode="unpaired",
            use_env=False,
            use_filter=False,
            host="mock",
            ua="mock",
            local_rcsb_database=str(mirror),
            fetch_templates=True,
            generate_plots=False,
        )

        seq_result = result.per_seq["complex"]
        tpl_dir = tmp_path / "complex" / "unpaired" / "templates"
        cif_a = tpl_dir / "1abc_A.cif"
        cif_b = tpl_dir / "1abc_B.cif"
        assert cif_a.is_file()
        assert cif_b.is_file()
        assert "data_" in cif_a.read_text()
        assert "data_" in cif_b.read_text()
        assert len(seq_result.template_files) == 2
        assert {Path(p).name for p in seq_result.template_files} == {
            "1abc_A.cif",
            "1abc_B.cif",
        }
        assert seq_result.m8_files
        assert result.templates is not None
        assert result.templates["complex"]["hit_count"] == 2
        assert {
            Path(p).name for p in result.templates["complex"]["cif_files"]
        } == {"1abc_A.cif", "1abc_B.cif"}
        assert not (tmp_path / ".template_cache").exists()


# ── downloaded ticket post-processing ────────────────
class TestProcessDownloadedTicket:
    def test_unpaired_and_paired_modes(self, tmp_path, monkeypatch):
        def fake_download(ticket_id, out_path, host="h", ua="u"):
            if ticket_id == "t-unpaired":
                _fake_tar_gz(out_path, UNPAIRED_TAR)
            elif ticket_id == "t-paired":
                _fake_tar_gz(out_path, PAIRED_TAR)
            else:
                raise AssertionError(f"unexpected ticket_id: {ticket_id}")

        monkeypatch.setattr(pipeline, "download_ticket", fake_download)

        out_dir = tmp_path / "out"
        unpaired_result = process_downloaded_ticket(
            "t-unpaired",
            "prot_u",
            [CHAIN_A, CHAIN_B],
            str(out_dir),
            mode_kind="unpaired",
            use_env=False,
            host="mock",
            ua="mock",
            fetch_templates=False,
            generate_plots=False,
        )
        ub = out_dir / "prot_u" / "unpaired"
        assert (ub / "uniref.a3m").is_file()
        assert (ub / "unpaired_0.a3m").is_file()
        assert (ub / "unpaired_1.a3m").is_file()
        assert any(_has_tail(f, "unpaired", "unpaired_0.a3m") for f in unpaired_result.files)
        assert unpaired_result.plots == []

        paired_result = process_downloaded_ticket(
            "t-paired",
            "prot_p",
            [CHAIN_A, CHAIN_B],
            str(out_dir),
            mode_kind="paired",
            use_env=False,
            host="mock",
            ua="mock",
            fetch_templates=False,
            generate_plots=False,
        )
        pb = out_dir / "prot_p" / "paired"
        assert (pb / "paired.a3m").is_file()
        assert (pb / "paired_0.a3m").is_file()
        assert (pb / "paired_1.a3m").is_file()
        assert any(_has_tail(f, "paired", "paired.a3m") for f in paired_result.files)
        assert paired_result.plots == []
