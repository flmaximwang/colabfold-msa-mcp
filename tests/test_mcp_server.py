"""Offline tests for the FastMCP server tools and stdio JSON-RPC transport."""

import asyncio
import io
import json
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest

import colabfold_msa_mcp.server as server_mod
from colabfold_msa_mcp import paired as paired_mod
from colabfold_msa_mcp import pipeline
from colabfold_msa_mcp import unpaired as unpaired_mod

EXPECTED_TOOLS = {
    "search_msa",
    "submit_msa_ticket",
    "poll_msa_ticket",
    "download_msa_ticket",
    "validate_protein_sequences",
    "merge_a3m_files",
    "inspect_a3m_file",
}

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

PDB70_MULTI = (
    "101\t1abc_A\t1.0\t0.5\t10\t5\t1\t2\t3\t4\t5\t6\n"
    "102\t2def_A\t1.0\t0.5\t10\t5\t1\t2\t3\t4\t5\t6\n"
)


def _fake_tar_gz(path, files):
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


def _tool_names():
    async def _list():
        return [tool.name for tool in await server_mod.mcp.list_tools()]

    return asyncio.run(_list())


def _parse_tool_result(result):
    if isinstance(result, dict):
        return result
    if isinstance(result, (list, tuple)) and result:
        item = result[0]
        text = getattr(item, "text", None)
        if text is not None:
            return json.loads(text)
    raise AssertionError(f"Unexpected call_tool result: {result!r}")


def _call_tool(name, arguments):
    raw = asyncio.run(server_mod.mcp.call_tool(name, arguments))
    return _parse_tool_result(raw)


# ── registration & import cleanliness ────────────────
class TestRegistration:
    def test_all_seven_tools_registered(self):
        names = _tool_names()
        assert len(names) == 7
        assert set(names) == EXPECTED_TOOLS

    def test_server_import_writes_nothing_to_stdout(self):
        proc = subprocess.run(
            [sys.executable, "-c", "import colabfold_msa_mcp.server"],
            capture_output=True,
            text=True,
            timeout=60,
        )
        assert proc.returncode == 0
        assert proc.stdout == ""


# ── validation / inspection / merge tools ────────────
class TestValidationInspectMergeTools:
    def test_validate_protein_sequences_valid_multichain(self, capsys):
        result = _call_tool(
            "validate_protein_sequences",
            {"sequences": ">complex\nMKT:ACD\n"},
        )
        assert result == {
            "valid": True,
            "records": [
                {
                    "name": "complex",
                    "chains": ["MKT", "ACD"],
                    "chain_lengths": [3, 3],
                    "total_length": 6,
                }
            ],
            "errors": [],
        }
        assert capsys.readouterr().out == ""

    def test_validate_protein_sequences_invalid_never_exits(self, capsys):
        result = _call_tool(
            "validate_protein_sequences",
            {"sequences": "MTSX"},
        )
        assert result["valid"] is False
        assert result["records"] == [
            {
                "name": "default",
                "chains": ["MTSX"],
                "chain_lengths": [4],
                "total_length": 4,
            }
        ]
        assert result["errors"]
        assert "invalid amino acid" in result["errors"][0]
        assert "['X']" in result["errors"][0]
        assert capsys.readouterr().out == ""

    def test_validate_protein_sequences_directory_returns_errors(self, tmp_path):
        result = _call_tool(
            "validate_protein_sequences",
            {"sequences": str(tmp_path)},
        )
        assert result["valid"] is False
        assert result["records"] == []
        assert result["errors"]

    def test_inspect_a3m_file_tool(self, tmp_path, capsys):
        a3m = tmp_path / "sample.a3m"
        a3m.write_text(">q\nACDE\n>h1\nACDE\n>h2\nAC-E\n")
        result = _call_tool(
            "inspect_a3m_file",
            {"a3m_path": str(a3m), "preview_headers": 2},
        )
        assert result["path"] == str(a3m)
        assert result["num_sequences"] == 3
        assert result["query_header"] == "q"
        assert result["query_length"] == 4
        assert result["sample_headers"] == ["q", "h1"]
        assert result["min_position_coverage"] == pytest.approx(2 / 3)
        assert result["max_position_coverage"] == pytest.approx(1.0)
        assert result["mean_coverage"] == pytest.approx(11 / 12)
        assert capsys.readouterr().out == ""

    def test_merge_a3m_files_inline_truncation(self, tmp_path):
        p1 = tmp_path / "one.a3m"
        p2 = tmp_path / "two.a3m"
        p1.write_text(">q1\nACDE\n")
        p2.write_text(">q2\nMKT\n")
        result = _call_tool(
            "merge_a3m_files",
            {"file_paths": [str(p1), str(p2)], "max_inline_chars": 10},
        )
        assert result["num_input_files"] == 2
        assert result["total_chars"] > 10
        assert result["truncated"] is True
        assert len(result["content"]) == 10
        assert result["content"] == ">q1\nACDE\n>"[:10]

    def test_merge_a3m_files_output_path(self, tmp_path):
        p1 = tmp_path / "one.a3m"
        p2 = tmp_path / "two.a3m"
        p1.write_text(">q1\nACDE\n")
        p2.write_text(">q2\nMKT\n")
        out_path = tmp_path / "nested" / "dir" / "merged.a3m"
        result = _call_tool(
            "merge_a3m_files",
            {
                "file_paths": [str(p1), str(p2)],
                "output_path": str(out_path),
            },
        )
        assert out_path.is_file()
        assert result["output_path"] == str(out_path)
        assert result["num_input_files"] == 2
        assert result["summary"]["num_sequences"] == 2
        assert ">q1" in out_path.read_text()
        assert ">q2" in out_path.read_text()


# ── search_msa ───────────────────────────────────────
class TestSearchMsaTool:
    def test_search_msa_structured_result(self, tmp_path, monkeypatch):
        tar_files = dict(UNPAIRED_TAR)
        tar_files["pdb70.m8"] = PDB70_MULTI
        monkeypatch.setattr(
            paired_mod,
            "_submit_and_download",
            _make_submitter(PAIRED_TAR),
        )
        monkeypatch.setattr(
            unpaired_mod,
            "_submit_and_download",
            _make_submitter(tar_files),
        )

        result = _call_tool(
            "search_msa",
            {
                "sequences": ">complex\nMKT:ACD\n",
                "output_dir": str(tmp_path),
                "pair_mode": "paired+unpaired",
                "use_env": False,
                "use_filter": False,
                "fetch_templates": False,
                "generate_plots": False,
            },
        )

        assert result["output_dir"] == str(tmp_path)
        assert result["pair_mode"] == "paired+unpaired"
        assert set(result["per_seq"]) == {"complex"}
        per = result["per_seq"]["complex"]
        for key in (
            "files",
            "plots",
            "m8_files",
            "template_files",
            "report",
            "a3m_summaries",
        ):
            assert key in per
        assert per["plots"] == []
        assert per["template_files"] == []
        assert len(per["m8_files"]) == 3
        a3m_paths = [f for f in per["files"] if f.endswith(".a3m")]
        assert a3m_paths
        assert set(per["a3m_summaries"]) == set(a3m_paths)
        for path, summary in per["a3m_summaries"].items():
            assert summary["path"] == path
            assert summary["num_sequences"] >= 2
            assert "query_length" in summary
        assert result["templates"] is not None
        assert result["templates"]["complex"]["hit_count"] == 2


# ── ticket tools ─────────────────────────────────────
class TestTicketTools:
    def test_submit_msa_ticket_single_record_succeeds(self, monkeypatch):
        captured = {}

        def fake_submit(chains, endpoint, mode, host="h", start_index=101):
            captured.update(
                chains=chains,
                endpoint=endpoint,
                mode=mode,
                host=host,
                start_index=start_index,
            )
            return (
                {"id": "ticket-42", "status": "NEW"},
                list(range(start_index, start_index + len(chains))),
            )

        monkeypatch.setattr(server_mod, "submit_ticket", fake_submit)

        result = _call_tool(
            "submit_msa_ticket",
            {
                "sequence": ">complex\nMKT:ACD\n",
                "mode_kind": "paired",
                "use_env": True,
                "pair_strategy": "complete",
                "start_index": 151,
                "host": "mock",
            },
        )

        assert result == {
            "ticket_id": "ticket-42",
            "status": "NEW",
            "name": "complex",
            "chains": ["MKT", "ACD"],
            "chain_ids": [151, 152],
            "endpoint": "ticket/pair",
            "mode": "paircomplete-env",
            "mode_kind": "paired",
            "host": "mock",
            "raw_response": {"id": "ticket-42", "status": "NEW"},
        }
        assert captured == {
            "chains": ["MKT", "ACD"],
            "endpoint": "ticket/pair",
            "mode": "paircomplete-env",
            "host": "mock",
            "start_index": 151,
        }

    def test_submit_msa_ticket_multirecord_errors_cleanly(self):
        # Direct tool function raises ValueError...
        with pytest.raises(ValueError) as excinfo:
            asyncio.run(
                server_mod.submit_msa_ticket(">a\nMKT\n>b\nACD\n")
            )
        message = str(excinfo.value)
        assert "one sequence record" in message
        assert ":" in message

        # ...and FastMCP surfaces it as a clean tool error, not a crash/exit.
        with pytest.raises(Exception) as tool_exc:
            _call_tool(
                "submit_msa_ticket",
                {"sequence": ">a\nMKT\n>b\nACD\n"},
            )
        assert "one sequence record" in str(tool_exc.value)

    def test_poll_msa_ticket(self, monkeypatch):
        captured = {}

        def fake_poll(ticket_id, host="h"):
            captured["ticket_id"] = ticket_id
            captured["host"] = host
            return {"id": ticket_id, "status": "COMPLETE"}

        monkeypatch.setattr(server_mod, "poll_ticket", fake_poll)

        result = _call_tool(
            "poll_msa_ticket",
            {"ticket_id": "ticket-42", "host": "mock"},
        )
        assert result == {
            "ticket_id": "ticket-42",
            "status": "COMPLETE",
            "host": "mock",
            "raw_response": {"id": "ticket-42", "status": "COMPLETE"},
        }
        assert captured == {"ticket_id": "ticket-42", "host": "mock"}

    @pytest.mark.parametrize(
        "mode_kind,tar_files,expected_rel",
        [
            (
                "unpaired",
                {**UNPAIRED_TAR, "pdb70.m8": PDB70_MULTI},
                "unpaired/unpaired_0.a3m",
            ),
            ("paired", PAIRED_TAR, "paired/paired.a3m"),
        ],
    )
    def test_download_msa_ticket(
        self,
        tmp_path,
        monkeypatch,
        mode_kind,
        tar_files,
        expected_rel,
    ):
        def fake_download(ticket_id, out_path, host="h", ua="u"):
            _fake_tar_gz(out_path, tar_files)

        monkeypatch.setattr(pipeline, "download_ticket", fake_download)

        out_dir = tmp_path / "results"
        result = _call_tool(
            "download_msa_ticket",
            {
                "ticket_id": "ticket-42",
                "name": "prot",
                "chains": ["MKT", "ACD"],
                "output_dir": str(out_dir),
                "mode_kind": mode_kind,
                "use_env": False,
                "fetch_templates": False,
                "generate_plots": False,
                "host": "mock",
            },
        )

        assert result["ticket_id"] == "ticket-42"
        assert result["name"] == "prot"
        assert result["output_dir"] == str(out_dir)
        assert result["mode_kind"] == mode_kind
        assert (out_dir / "prot" / expected_rel).is_file()
        assert result["plots"] == []
        assert result["report"] == ""
        a3m_paths = [f for f in result["files"] if f.endswith(".a3m")]
        assert a3m_paths
        assert set(result["a3m_summaries"]) == set(a3m_paths)
        for summary in result["a3m_summaries"].values():
            assert summary["num_sequences"] >= 2
        if mode_kind == "unpaired":
            assert len(result["m8_files"]) == 3
        else:
            assert result["m8_files"] == []
        assert result["template_files"] == []


# ── strict stdout cleanliness across tools ───────────
class TestStdoutCleanliness:
    def test_tool_invocations_write_nothing_to_stdout(
        self, tmp_path, monkeypatch, capsys
    ):
        # Prepare minimal inputs.
        a3m = tmp_path / "sample.a3m"
        a3m.write_text(">q\nACDE\n>h\nAC-E\n")
        out_dir = tmp_path / "out"

        def fake_submit(chains, endpoint, mode, host="h", start_index=101):
            return {"id": "ticket-1", "status": "NEW"}, [start_index]

        def fake_poll(ticket_id, host="h"):
            return {"id": ticket_id, "status": "COMPLETE"}

        def fake_download(ticket_id, out_path, host="h", ua="u"):
            _fake_tar_gz(
                out_path,
                {
                    "uniref.a3m": ">101\nMKT\n>|hit\nMKT\n",
                    "pdb70.m8": "101\t1abc_A\t1.0\t0.5\t10\t5\t1\t2\t3\t4\t5\t6\n",
                },
            )

        monkeypatch.setattr(server_mod, "submit_ticket", fake_submit)
        monkeypatch.setattr(server_mod, "poll_ticket", fake_poll)
        monkeypatch.setattr(pipeline, "download_ticket", fake_download)
        monkeypatch.setattr(
            paired_mod,
            "_submit_and_download",
            _make_submitter(
                {"pair.a3m": ">101\nMKT\n>|hit\nMKT\n"}
            ),
        )
        monkeypatch.setattr(
            unpaired_mod,
            "_submit_and_download",
            _make_submitter(
                {"uniref.a3m": ">101\nMKT\n>|hit\nMKT\n"}
            ),
        )

        _call_tool(
            "validate_protein_sequences", {"sequences": ">c\nMKT:ACD\n"}
        )
        _call_tool("validate_protein_sequences", {"sequences": "MTSX"})
        _call_tool(
            "inspect_a3m_file",
            {"a3m_path": str(a3m), "preview_headers": 2},
        )
        _call_tool("merge_a3m_files", {"file_paths": [str(a3m)]})
        _call_tool(
            "search_msa",
            {
                "sequences": "MKT",
                "output_dir": str(out_dir / "search"),
                "use_env": False,
                "use_filter": False,
                "fetch_templates": False,
                "generate_plots": False,
            },
        )
        _call_tool(
            "submit_msa_ticket",
            {"sequence": "MKT", "host": "mock"},
        )
        _call_tool(
            "poll_msa_ticket",
            {"ticket_id": "ticket-1", "host": "mock"},
        )
        _call_tool(
            "download_msa_ticket",
            {
                "ticket_id": "ticket-1",
                "name": "prot",
                "chains": ["MKT"],
                "output_dir": str(out_dir / "ticket"),
                "use_env": False,
                "fetch_templates": False,
                "generate_plots": False,
                "host": "mock",
            },
        )

        captured = capsys.readouterr()
        assert captured.out == ""


# ── real stdio JSON-RPC protocol test ────────────────
class TestStdioProtocol:
    def test_real_stdio_jsonrpc_initialize_and_tools_list(self):
        payload = (
            json.dumps(
                {
                    "jsonrpc": "2.0",
                    "id": 1,
                    "method": "initialize",
                    "params": {
                        "protocolVersion": "2024-11-05",
                        "capabilities": {},
                        "clientInfo": {"name": "pytest", "version": "0.1.0"},
                    },
                }
            )
            + "\n"
            + json.dumps(
                {"jsonrpc": "2.0", "method": "notifications/initialized"}
            )
            + "\n"
            + json.dumps(
                {
                    "jsonrpc": "2.0",
                    "id": 2,
                    "method": "tools/list",
                    "params": {},
                }
            )
            + "\n"
        )

        proc = subprocess.run(
            [sys.executable, "-m", "colabfold_msa_mcp.server"],
            input=payload,
            capture_output=True,
            text=True,
            timeout=60,
        )

        assert proc.returncode == 0
        lines = proc.stdout.splitlines()
        assert lines, "no stdout JSON-RPC responses received"
        # Every stdout line must be valid JSON (zero non-JSON pollution).
        messages = [json.loads(line) for line in lines]
        assert all(msg.get("jsonrpc") == "2.0" for msg in messages)

        by_id = {msg["id"]: msg for msg in messages if "id" in msg}
        assert 1 in by_id and 2 in by_id
        assert "result" in by_id[1]
        assert "serverInfo" in by_id[1]["result"]

        tools = by_id[2]["result"]["tools"]
        assert {tool["name"] for tool in tools} == EXPECTED_TOOLS
