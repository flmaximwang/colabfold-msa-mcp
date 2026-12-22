"""Offline tests for the standalone ``colabfold-msa`` CLI."""

import io
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

from colabfold_msa_mcp import cli
from colabfold_msa_mcp import paired as paired_mod
from colabfold_msa_mcp import unpaired as unpaired_mod

SINGLE_UNPAIRED_TAR = {
    "uniref.a3m": ">101\nMKT\n>|uniref|hit1\nMKT\n",
}


def _fake_tar_gz(path, files):
    with tarfile.open(path, "w:gz") as tar:
        for name, content in files.items():
            data = content.encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))


def _make_submitter(tar_files, calls=None):
    def _submit_and_download(
        seqs, out_dir, endpoint, mode, host, ua, tar_name="out.tar.gz"
    ):
        if calls is not None:
            calls.append(
                {
                    "seqs": seqs,
                    "out_dir": out_dir,
                    "endpoint": endpoint,
                    "mode": mode,
                    "host": host,
                    "ua": ua,
                    "tar_name": tar_name,
                }
            )
        path = str(Path(out_dir) / tar_name)
        _fake_tar_gz(path, tar_files)
        return path, list(range(101, 101 + len(seqs)))

    return _submit_and_download


def _cli_cmd(*args):
    exe = shutil.which("colabfold-msa")
    if exe:
        return [exe, *args]
    return [sys.executable, "-m", "colabfold_msa_mcp.cli", *args]


class TestCliHelp:
    def test_help_exits_zero_and_lists_expected_flags(self):
        proc = subprocess.run(
            _cli_cmd("--help"),
            capture_output=True,
            text=True,
            timeout=60,
        )
        assert proc.returncode == 0
        for flag in (
            "--pair-mode",
            "--no-fetch-templates",
            "--no-plots",
            "--local-rcsb-database",
        ):
            assert flag in proc.stdout


class TestCliMainMocked:
    def test_main_with_no_plots_writes_output_files(
        self, tmp_path, monkeypatch, capsys
    ):
        calls = []
        monkeypatch.setattr(
            paired_mod,
            "_submit_and_download",
            _make_submitter(
                {"pair.a3m": ">101\nMKT\n>|hit\nMKT\n"}, calls
            ),
        )
        monkeypatch.setattr(
            unpaired_mod,
            "_submit_and_download",
            _make_submitter(SINGLE_UNPAIRED_TAR, calls),
        )

        output = tmp_path / "msa_out"
        cli.main(
            [
                "-i",
                "MKT",
                "-o",
                str(output),
                "--pair-mode",
                "unpaired",
                "--no-env",
                "--no-filter",
                "--no-fetch-templates",
                "--no-plots",
                "--host",
                "mock",
            ]
        )

        captured = capsys.readouterr()
        assert captured.out == ""
        assert "[ok] done!" in captured.err

        # Unpaired output files exist (input raw sequence -> "default" name)
        base = output / "default"
        assert (base / "unpaired" / "unpaired.a3m").is_file()
        assert (base / "unpaired" / "uniref.a3m").is_file()
        assert (base / "paired" / "paired.a3m").is_file()
        assert list(base.rglob("*.png")) == []

        # CLI flags reached the API call
        assert len(calls) == 1
        assert calls[0]["endpoint"] == "ticket/msa"
        assert calls[0]["mode"] == "nofilter"
        assert calls[0]["host"] == "mock"


class TestCliErrors:
    def test_invalid_sequence_exits_one_stderr_only(self, tmp_path):
        proc = subprocess.run(
            _cli_cmd("-i", "MTSX", "-o", str(tmp_path / "out")),
            capture_output=True,
            text=True,
            timeout=60,
        )
        assert proc.returncode == 1
        assert proc.stdout == ""
        assert "error:" in proc.stderr.lower()
        assert "invalid amino acid" in proc.stderr

    def test_directory_input_exits_one_stderr_only(self, tmp_path):
        proc = subprocess.run(
            _cli_cmd("-i", str(tmp_path), "-o", str(tmp_path / "out")),
            capture_output=True,
            text=True,
            timeout=60,
        )
        assert proc.returncode == 1
        assert proc.stdout == ""
        assert "error:" in proc.stderr.lower()
        assert "directory" in proc.stderr.lower()
