"""Offline tests for FASTA/A3M I/O and the MMseqs2 API transport layer."""

import pytest

from colabfold_msa_mcp import http
from colabfold_msa_mcp.api import (
    DEFAULT_HOST,
    DEFAULT_UA,
    poll_ticket,
    resolve_endpoint_and_mode,
    submit_ticket,
    download_ticket,
)
from colabfold_msa_mcp.io import (
    inspect_a3m,
    merge_a3m,
    parse_fasta,
    parse_sequence_input,
    validate,
)


# ── parse_fasta ──────────────────────────────────────
class TestParseFasta:
    def test_single_sequence(self):
        result = parse_fasta(">seq1\nMTSENLYFQG\n")
        assert result == [("seq1", "MTSENLYFQG")]

    def test_multiple_sequences(self):
        text = ">seq1\nMTSENLYFQG\n>seq2\nACDEFGHIK\n>seq3\nWPKL\n"
        assert parse_fasta(text) == [
            ("seq1", "MTSENLYFQG"),
            ("seq2", "ACDEFGHIK"),
            ("seq3", "WPKL"),
        ]

    def test_sequence_with_description(self):
        text = ">seq1 some description here\nMTSENLYFQG\n"
        assert parse_fasta(text) == [("seq1", "MTSENLYFQG")]

    def test_multi_line_fasta(self):
        text = ">seq1\nMTSEN\nLYFQG\n"
        assert parse_fasta(text) == [("seq1", "MTSENLYFQG")]

    def test_empty(self):
        assert parse_fasta("") == []
        assert parse_fasta("   \n\n") == []

    def test_bare_sequence(self):
        assert parse_fasta("MTSENLYFQG") == [("default", "MTSENLYFQG")]

    def test_lowercase_to_uppercase(self):
        text = ">seq1\nmtsenlyfqg\n"
        assert parse_fasta(text) == [("seq1", "MTSENLYFQG")]

    def test_empty_header(self):
        text = ">\nMTSEN\n"
        assert parse_fasta(text) == [("default", "MTSEN")]

    def test_empty_sequence_after_header(self):
        text = ">seq1\n>seq2\nMTS\n"
        assert parse_fasta(text) == [("seq2", "MTS")]

    def test_trailing_newline(self):
        text = ">seq1\nMTSENLYFQG\n\n"
        assert parse_fasta(text) == [("seq1", "MTSENLYFQG")]


# ── parse_sequence_input ─────────────────────────────
class TestParseSequenceInput:
    def test_raw_sequence(self):
        assert parse_sequence_input("mtsen") == [("default", "MTSEN")]

    def test_multi_chain_raw_sequence(self):
        assert parse_sequence_input("MKT:ACD") == [("default", "MKT:ACD")]

    def test_inline_fasta(self):
        text = ">prot_a\nMKT\n>prot_b\nACD\n"
        assert parse_sequence_input(text) == [
            ("prot_a", "MKT"),
            ("prot_b", "ACD"),
        ]

    def test_fasta_file_path(self, tmp_path):
        path = tmp_path / "input.fasta"
        path.write_text(">prot\nMTSEN\n")
        assert parse_sequence_input(str(path)) == [("prot", "MTSEN")]

    def test_directory_raises_value_error(self, tmp_path):
        with pytest.raises(ValueError, match="directory"):
            parse_sequence_input(str(tmp_path))


# ── validate ─────────────────────────────────────────
def _assert_value_error_not_system_exit(seqs):
    """validate() must raise ValueError and never call sys.exit()."""
    try:
        validate(seqs)
    except SystemExit:
        pytest.fail("validate() called sys.exit() instead of raising ValueError")
    except ValueError as exc:
        assert "invalid amino acid" in str(exc)
        return exc
    else:
        pytest.fail("validate() did not raise ValueError")


class TestValidate:
    def test_valid_all_standard_aas(self):
        validate([("all", "ACDEFGHIKLMNPQRSTVWY")])

    def test_valid_multi_chain(self):
        validate([("complex", "MKT:ACD")])

    def test_valid_lowercase(self):
        validate([("low", "mtsenlyfqg")])

    @pytest.mark.parametrize(
        "name,seq,expected_bad",
        [
            ("bad_x", "MTSX", ["X"]),
            ("bad_star", "ACD*FGHIK", ["*"]),
            ("bad_digit", "MTS3NLYFQG", ["3"]),
        ],
    )
    def test_invalid_characters_raise_value_error_not_system_exit(
        self, name, seq, expected_bad
    ):
        exc = _assert_value_error_not_system_exit([(name, seq)])
        assert str(exc) == (
            f"Sequence '{name}' contains invalid amino acid characters: "
            f"{expected_bad}"
        )

    def test_invalid_character_in_second_chain(self):
        exc = _assert_value_error_not_system_exit([("complex", "MKT:ACX")])
        assert "Sequence 'complex'" in str(exc)

    def test_empty_sequence_list_raises_value_error(self):
        with pytest.raises(ValueError):
            validate([])


# ── merge_a3m ────────────────────────────────────────
class TestMergeA3M:
    def test_merge_single_file(self, tmp_path):
        path = tmp_path / "one.a3m"
        path.write_text(">seq1\nMTSENLYFQG\n")
        result = merge_a3m([str(path)])
        assert ">seq1" in result
        assert "MTSENLYFQG" in result
        assert result.endswith("\n")

    def test_merge_multiple_files_order_preserved(self, tmp_path):
        p1 = tmp_path / "one.a3m"
        p2 = tmp_path / "two.a3m"
        p1.write_text(">seq1\nMTSENLYFQG\n")
        p2.write_text(">seq2\nWPKL\n")
        result = merge_a3m([str(p1), str(p2)])
        assert result.count(">seq") == 2
        assert result.index("MTSENLYFQG") < result.index("WPKL")

    def test_merge_empty_file(self, tmp_path):
        path = tmp_path / "empty.a3m"
        path.write_text("")
        assert merge_a3m([str(path)]) == "\n"


# ── inspect_a3m ──────────────────────────────────────
class TestInspectA3M:
    def test_sequence_count_query_header_length_and_coverage(self, tmp_path):
        path = tmp_path / "sample.a3m"
        path.write_text(
            ">query1\n"
            "ACDE\n"
            ">hit1\n"
            "ACDE\n"
            ">hit2\n"
            "AC-E\n"
        )
        info = inspect_a3m(str(path))
        assert info["path"] == str(path)
        assert info["num_sequences"] == 3
        assert info["query_header"] == "query1"
        assert info["query_length"] == 4
        assert info["min_position_coverage"] == pytest.approx(2 / 3)
        assert info["max_position_coverage"] == pytest.approx(1.0)
        assert info["mean_coverage"] == pytest.approx(11 / 12)
        assert info["sample_headers"] == ["query1", "hit1", "hit2"]

    def test_lowercase_insertions_stripped_for_alignment_length(self, tmp_path):
        path = tmp_path / "lower.a3m"
        path.write_text(
            ">q\n"
            "ACxxDE\n"
            ">h1\n"
            "ACDE\n"
            ">h2\n"
            "AC-E\n"
        )
        info = inspect_a3m(str(path))
        assert info["query_length"] == 4
        assert info["num_sequences"] == 3
        assert info["max_position_coverage"] == pytest.approx(1.0)
        assert info["min_position_coverage"] == pytest.approx(2 / 3)
        assert info["mean_coverage"] == pytest.approx(11 / 12)

    def test_preview_headers_cap(self, tmp_path):
        path = tmp_path / "many.a3m"
        lines = [">query\nACDE\n"]
        lines.extend(f">hit{i}\nACDE\n" for i in range(11))
        path.write_text("".join(lines))

        default_info = inspect_a3m(str(path))
        assert len(default_info["sample_headers"]) == 10
        assert default_info["sample_headers"][0] == "query"

        capped = inspect_a3m(str(path), preview_headers=2)
        assert capped["sample_headers"] == ["query", "hit0"]

    def test_empty_a3m_returns_zero_stats(self, tmp_path):
        path = tmp_path / "empty.a3m"
        path.write_text("")
        info = inspect_a3m(str(path))
        assert info["num_sequences"] == 0
        assert info["query_header"] == ""
        assert info["query_length"] == 0
        assert info["mean_coverage"] == 0.0
        assert info["min_position_coverage"] == 0.0
        assert info["max_position_coverage"] == 0.0
        assert info["sample_headers"] == []


# ── API constants / mode resolution ──────────────────
class TestApiConstants:
    def test_default_host(self):
        assert DEFAULT_HOST == "https://api.colabfold.com"

    def test_default_ua(self):
        assert "colabfold_msa/2.0" in DEFAULT_UA
        assert "sokrypton/ColabFold" in DEFAULT_UA


class TestResolveEndpointAndMode:
    @pytest.mark.parametrize(
        "use_env,use_filter,expected_mode",
        [
            (True, True, "env"),
            (True, False, "env-nofilter"),
            (False, True, "all"),
            (False, False, "nofilter"),
        ],
    )
    def test_unpaired_combinations(self, use_env, use_filter, expected_mode):
        endpoint, mode = resolve_endpoint_and_mode(
            "unpaired", use_env=use_env, use_filter=use_filter
        )
        assert endpoint == "ticket/msa"
        assert mode == expected_mode

    @pytest.mark.parametrize(
        "use_env,pair_strategy,expected_mode",
        [
            (True, "greedy", "pairgreedy-env"),
            (False, "greedy", "pairgreedy"),
            (True, "complete", "paircomplete-env"),
            (False, "complete", "paircomplete"),
        ],
    )
    def test_paired_combinations(self, use_env, pair_strategy, expected_mode):
        endpoint, mode = resolve_endpoint_and_mode(
            "paired", use_env=use_env, pair_strategy=pair_strategy
        )
        assert endpoint == "ticket/pair"
        assert mode == expected_mode

    @pytest.mark.parametrize("mode_kind", ["", "invalid", "both"])
    def test_invalid_mode_raises_value_error(self, mode_kind):
        with pytest.raises(ValueError, match="mode_kind"):
            resolve_endpoint_and_mode(mode_kind)


# ── API transport with mocked urlopen ────────────────
def _patch_urlopen(monkeypatch, payload):
    captured = []

    class _FakeResponse:
        def __init__(self, response_payload):
            self._payload = response_payload
            self._sent = False

        def read(self, n=-1):
            if self._sent:
                return b""
            self._sent = True
            return self._payload

        def __enter__(self):
            return self

        def __exit__(self, *exc_info):
            return False

    def fake_urlopen(req, timeout=None):
        captured.append((req, timeout))
        return _FakeResponse(payload)

    monkeypatch.setattr(http, "urlopen", fake_urlopen)
    return captured


class TestApiMockedTransport:
    def test_submit_ticket_form_body_and_user_agent(self, monkeypatch):
        payload = b'{"id": "ticket-1", "status": "NEW"}'
        captured = _patch_urlopen(monkeypatch, payload)

        resp, Ms = submit_ticket(
            ["MKT", "ACD"],
            "ticket/msa",
            "env",
            host="https://example.test",
            ua="submit-ua",
        )

        assert resp == {"id": "ticket-1", "status": "NEW"}
        assert Ms == [101, 102]
        assert len(captured) == 1
        req, timeout = captured[0]
        assert req.full_url == "https://example.test/ticket/msa"
        assert req.get_method() == "POST"
        # Exact reference encoding: no URL quoting of q, joined with '&'.
        assert req.data == b"q=>101\nMKT\n>102\nACD&mode=env"
        assert req.get_header("User-agent") == "submit-ua"
        assert (
            req.get_header("Content-type")
            == "application/x-www-form-urlencoded"
        )
        assert timeout == 30

    def test_submit_ticket_custom_start_index(self, monkeypatch):
        captured = _patch_urlopen(monkeypatch, b'{"id": "t2", "status": "NEW"}')
        resp, Ms = submit_ticket(
            ["MKT"],
            "ticket/pair",
            "pairgreedy-env",
            host="https://example.test",
            ua="ua2",
            start_index=201,
        )
        assert resp == {"id": "t2", "status": "NEW"}
        assert Ms == [201]
        req, _ = captured[0]
        assert req.data == b"q=>201\nMKT&mode=pairgreedy-env"

    def test_poll_ticket_get_and_user_agent(self, monkeypatch):
        payload = b'{"id": "ticket-1", "status": "COMPLETE"}'
        captured = _patch_urlopen(monkeypatch, payload)

        resp = poll_ticket(
            "ticket-1", host="https://example.test", ua="poll-ua"
        )

        assert resp == {"id": "ticket-1", "status": "COMPLETE"}
        req, timeout = captured[0]
        assert req.full_url == "https://example.test/ticket/ticket-1"
        assert req.get_method() == "GET"
        assert req.get_header("User-agent") == "poll-ua"
        assert timeout == 30

    def test_download_ticket_writes_stream_and_headers(self, monkeypatch, tmp_path):
        captured = _patch_urlopen(monkeypatch, b"TARBALL-BYTES")
        out_path = tmp_path / "result.tar.gz"

        download_ticket(
            "ticket-1",
            str(out_path),
            host="https://example.test",
            ua="download-ua",
        )

        assert out_path.read_bytes() == b"TARBALL-BYTES"
        req, timeout = captured[0]
        assert req.full_url == "https://example.test/result/download/ticket-1"
        assert req.get_method() == "GET"
        assert req.get_header("User-agent") == "download-ua"
        assert timeout == 300
