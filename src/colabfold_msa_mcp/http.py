"""ColabFold MMseqs2 API HTTP transport (pure stdlib urllib).

Contains only raw HTTP requests (POST / GET / download stream) and server
defaults. API semantics and retry logic live in :mod:`colabfold_msa_mcp.api`.
"""

import json
from urllib.request import Request, urlopen

# ── Defaults ─────────────────────────────────────────
DEFAULT_HOST = "https://api.colabfold.com"
DEFAULT_UA = (
    "colabfold_msa/2.0 (standalone; https://github.com/sokrypton/ColabFold)"
)


def _post(url: str, data: dict, ua: str) -> dict:
    """POST ``application/x-www-form-urlencoded`` and return the JSON dict.

    The body is encoded exactly as ``"&".join(f"{k}={v}" ...)`` for
    compatibility with the ColabFold MMseqs2 API.
    """
    body = "&".join(f"{k}={v}" for k, v in data.items()).encode()
    req = Request(
        url,
        data=body,
        method="POST",
        headers={
            "User-Agent": ua,
            "Content-Type": "application/x-www-form-urlencoded",
        },
    )
    with urlopen(req, timeout=30) as resp:
        return json.loads(resp.read().decode())


def _get(url: str, ua: str) -> dict:
    """GET a JSON response and return it as a dict."""
    req = Request(url, headers={"User-Agent": ua})
    with urlopen(req, timeout=30) as resp:
        return json.loads(resp.read().decode())


def _download(url: str, out_path: str, ua: str) -> None:
    """GET a byte stream and write it to ``out_path``."""
    req = Request(url, headers={"User-Agent": ua})
    with urlopen(req, timeout=300) as resp:
        with open(out_path, "wb") as f:
            while True:
                chunk = resp.read(8192)
                if not chunk:
                    break
                f.write(chunk)
