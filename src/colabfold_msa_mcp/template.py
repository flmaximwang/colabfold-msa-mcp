"""Template search result layout: pdb70.m8 distribution and template structures.

Template structures come from two sources:

- network: download CIF files from files.rcsb.org and split per chain
  (:func:`_download_and_split_templates`);
- local: read PDB files from an RCSB divided PDB mirror, convert to CIF with
  biotite, and split per chain (:func:`_split_templates_from_local`, enabled
  by ``local_rcsb_database``).

Both modes produce identical output (CIF) inside each sequence's
``unpaired/templates/`` directory. ``pdb70.m8`` is only attached to the
unpaired (msa) ticket, so all template handling belongs under ``unpaired/``.
"""

import gzip
import io
import os
import shutil
import sys
import time
from typing import Dict, List, Optional, Tuple
from urllib.request import Request, urlopen

from biotite.structure.io import pdb, pdbx


# Type alias for the structured template metadata returned by _handle_templates
TemplateMetadata = Dict[str, Dict[str, List[str] | int]]


def _extract_chain_from_cif(cif_path: str, chain: str, out_path: str) -> bool:
    """Extract atom records for the requested chain/entity into a new CIF.

    ``chain`` may be:

    - an ``auth_asym_id`` (e.g. ``"C"``, ``"a"``) -- matched against the
      ``auth_asym_id`` column;
    - an ``entity_id`` (numeric, e.g. ``"1"``) -- extracts all chains of that
      entity.

    Case mismatches are handled automatically.
    """
    try:
        with open(cif_path) as f:
            lines = f.readlines()

        # === Pass 1: scan structure ===
        # 1) Parse entity -> strand mapping
        entity_strands: dict = {}  # entity_id -> [auth_asym_id, ...]
        current_eid = None
        for line in lines:
            if line.startswith("_entity_poly.entity_id"):
                val = line.split(None, 1)
                if len(val) >= 2:
                    current_eid = val[1].strip().rstrip(";")
            elif (
                line.startswith("_entity_poly.pdbx_strand_id")
                and current_eid is not None
            ):
                val = line.split(None, 1)
                if len(val) >= 2:
                    strand_str = val[1].strip().rstrip(";")
                    entity_strands[current_eid] = [
                        s.strip() for s in strand_str.split(",")
                    ]

        # 2) Parse atom_site column indices
        label_col = auth_col = -1
        in_atom_loop = False
        cols: List[str] = []
        for line in lines:
            if line.startswith("loop_"):
                in_atom_loop = True
                cols = []
                continue
            if in_atom_loop:
                if line.startswith("_atom_site."):
                    col_name = line.split()[0]
                    cols.append(col_name)
                    if col_name == "_atom_site.label_asym_id":
                        label_col = len(cols) - 1
                    if col_name == "_atom_site.auth_asym_id":
                        auth_col = len(cols) - 1
                elif line.strip() == "" or line.startswith("#"):
                    in_atom_loop = False

        # 3) Collect all available auth_asym_id values
        auth_set: set = set()
        in_atom_loop = False
        idx = 0
        for line in lines:
            if line.startswith("loop_"):
                in_atom_loop = True
                idx = 0
                continue
            if in_atom_loop:
                if line.startswith("_atom_site."):
                    idx += 1
                elif line.strip() == "" or line.startswith("#"):
                    in_atom_loop = False
                elif auth_col >= 0 and line.startswith(("ATOM", "HETATM")):
                    parts = line.split()
                    if len(parts) > auth_col:
                        auth_set.add(parts[auth_col])

        # === Match target ===
        # chain may be an auth_asym_id (letter) or an entity_id (numeric)
        target_chains: list = []

        # Try as entity_id first
        if chain in entity_strands:
            target_chains = entity_strands[chain]
        else:
            # Try exact auth_asym_id match
            if chain in auth_set:
                target_chains = [chain]
            else:
                # Try case-insensitive auth_asym_id match
                for ac in auth_set:
                    if ac.lower() == chain.lower():
                        target_chains.append(ac)
                # Finally try case-insensitive label_asym_id
                if not target_chains and label_col >= 0:
                    label_set: set = set()
                    in_atom_loop = False
                    idx = 0
                    for line in lines:
                        if line.startswith("loop_"):
                            in_atom_loop = True
                            idx = 0
                            continue
                        if in_atom_loop:
                            if line.startswith("_atom_site."):
                                idx += 1
                            elif line.strip() == "" or line.startswith("#"):
                                in_atom_loop = False
                            elif line.startswith(("ATOM", "HETATM")):
                                parts = line.split()
                                if len(parts) > label_col:
                                    label_set.add(parts[label_col])
                    for lc in label_set:
                        if (
                            lc.lower() == chain.lower()
                            and lc not in target_chains
                        ):
                            target_chains.append(lc)

        if not target_chains:
            print(
                f"  [!] CIF {cif_path}: chain/entity '{chain}' not found "
                f"(auth: {sorted(auth_set)})",
                file=sys.stderr,
            )
            return False

        # === Pass 2: filter atom lines ===
        in_atom_loop = False
        idx = 0
        auth_col2 = label_col2 = -1
        cols2: List[str] = []
        out: List[str] = []

        def _should_keep(parts: list) -> bool:
            for tc in target_chains:
                if (
                    auth_col2 >= 0
                    and len(parts) > auth_col2
                    and parts[auth_col2] == tc
                ):
                    return True
                if (
                    label_col2 >= 0
                    and len(parts) > label_col2
                    and parts[label_col2] == tc
                ):
                    return True
            return False

        for line in lines:
            if line.startswith("loop_"):
                in_atom_loop = True
                idx = 0
                cols2 = []
                auth_col2 = label_col2 = -1
                out.append(line)
                continue
            if in_atom_loop:
                if line.startswith("_atom_site."):
                    col_name = line.split()[0]
                    cols2.append(col_name)
                    if col_name == "_atom_site.label_asym_id":
                        label_col2 = len(cols2) - 1
                    if col_name == "_atom_site.auth_asym_id":
                        auth_col2 = len(cols2) - 1
                    out.append(line)
                elif line.strip() == "" or line.startswith("#"):
                    in_atom_loop = False
                    out.append(line)
                else:
                    parts = line.split()
                    if _should_keep(parts):
                        out.append(line)
            else:
                out.append(line)

        atom_count = sum(
            1 for l in out if l.startswith(("ATOM", "HETATM"))
        )
        if atom_count == 0:
            print(
                f"  [!] CIF {cif_path}: no atom records after matching "
                f"chain(s) {target_chains}",
                file=sys.stderr,
            )
            return False

        with open(out_path, "w") as f:
            f.writelines(out)
        return True
    except Exception as e:
        print(
            f"  [!] CIF chain filter failed {cif_path} [{chain}]: {e}",
            file=sys.stderr,
        )
        return False


# ── Local RCSB mirror reading ────────────────────────
def _find_local_pdb(db_root: str, pdb_id: str) -> Optional[str]:
    """Locate a PDB file in the local RCSB rsync mirror.

    Standard RCSB divided layout: ``{db_root}/{id[1:3]}/pdb{id}.ent.gz``
    (synced from rsync.rcsb.org:33444 ftp_data/structures/divided/pdb/).
    """
    if len(pdb_id) < 3:
        return None
    candidates = [
        os.path.join(db_root, pdb_id[1:3], f"pdb{pdb_id}.ent.gz"),
        os.path.join(db_root, pdb_id[1:3], f"pdb{pdb_id}.ent"),
    ]
    for c in candidates:
        if os.path.isfile(c):
            return c
    return None


def _sequence_ms(
    named_seqs: List[Tuple[str, str]], Ms: List[int]
) -> List[Tuple[str, str, List[int]]]:
    """Allocate submission indices ``Ms`` to named sequences by chain count.

    A sequence record with ``':'`` carries multiple chains; the pipeline
    passes one named record per job, so a single name can own several ``M``
    values. Callers with one record per chain map one-to-one.
    """
    mapping: List[Tuple[str, str, List[int]]] = []
    offset = 0
    for name, seq in named_seqs:
        chain_count = len(seq.split(":")) if ":" in seq else 1
        if offset < len(Ms):
            m_list = Ms[offset : offset + chain_count]
        else:
            m_list = []
        mapping.append((name, seq, m_list))
        offset += chain_count
    return mapping


def _split_templates_from_local(
    chain_templates: Dict[int, List[Tuple[str, Optional[str]]]],
    Ms: List[int],
    named_seqs: List[Tuple[str, str]],
    out_dir: str,
    db_root: str,
) -> Dict[str, List[str]]:
    """Read PDB files from a local RCSB mirror, convert to CIF, split per chain.

    Output format matches the download mode (CIF); only network download is
    replaced by local mirror reads. Returns ``{seq_name: [cif_path, ...]}``.
    """
    cif_files_by_name: Dict[str, List[str]] = {
        name: [] for name, _ in named_seqs
    }
    # Collect all unique PDB IDs
    all_pdbs: set = set()
    for entries in chain_templates.values():
        for pdb_id, _ in entries:
            all_pdbs.add(pdb_id.lower())
    if not all_pdbs:
        return cif_files_by_name

    pdb_list = sorted(all_pdbs)
    total = len(pdb_list)
    print(
        f"  [->] local templates: {total} PDB(s) (mirror {db_root})",
        file=sys.stderr,
    )

    cache = os.path.join(out_dir, ".template_cache")
    os.makedirs(cache, exist_ok=True)

    # Read each PDB from the local mirror -> AtomArray
    arrays: Dict[str, object] = {}
    missing: List[str] = []
    for pdb_id in pdb_list:
        src = _find_local_pdb(db_root, pdb_id)
        if src is None:
            missing.append(pdb_id)
            continue
        try:
            if src.endswith(".gz"):
                with gzip.open(src, "rt") as f:
                    text = f.read()
            else:
                with open(src) as f:
                    text = f.read()
            buf = io.StringIO(text)
            arrays[pdb_id] = pdb.get_structure(pdb.PDBFile.read(buf))[0]
        except Exception as e:
            print(f"  [!] {pdb_id} read failed: {e}", file=sys.stderr)
            missing.append(pdb_id)
    if missing:
        print(
            f"  [!] missing from local mirror: {', '.join(missing)}",
            file=sys.stderr,
        )

    # For each sequence extract its chains from the AtomArray and write CIF
    chain_downloaded = 0
    for name, _seq, m_list in _sequence_ms(named_seqs, Ms):
        relevant_ms = [M for M in m_list if M in chain_templates]
        if not relevant_ms:
            continue
        tpl_dir = os.path.join(out_dir, name, "unpaired", "templates")
        os.makedirs(tpl_dir, exist_ok=True)
        files_for_name = cif_files_by_name.setdefault(name, [])
        chain_count = 0
        for M in relevant_ms:
            for pdb_id, chain in chain_templates[M]:
                pdb_id = pdb_id.lower()
                arr = arrays.get(pdb_id)
                if arr is None:
                    continue
                try:
                    if chain:
                        sub = arr[arr.chain_id == chain]
                        if sub.array_length() == 0:
                            print(
                                f"  [!] {pdb_id} has no chain {chain}, skipping",
                                file=sys.stderr,
                            )
                            continue
                        dst = os.path.join(tpl_dir, f"{pdb_id}_{chain}.cif")
                    else:
                        sub = arr
                        dst = os.path.join(tpl_dir, f"{pdb_id}.cif")
                    buf = io.StringIO()
                    cif = pdbx.CIFFile()
                    pdbx.set_structure(cif, sub)
                    cif.write(buf)
                    with open(dst, "w") as f:
                        f.write(buf.getvalue())
                    chain_count += 1
                    if dst not in files_for_name:
                        files_for_name.append(dst)
                except Exception as e:
                    print(
                        f"  [!] {pdb_id} CIF write failed: {e}",
                        file=sys.stderr,
                    )
        chain_downloaded += chain_count
        if chain_count > 0:
            print(
                f"    [ok] {name}: {chain_count} template(s) -> {tpl_dir}",
                file=sys.stderr,
            )

    shutil.rmtree(cache, ignore_errors=True)
    if chain_downloaded > 0:
        print(
            f"  [ok] templates: {chain_downloaded} CIF(s) (split per chain, "
            "local mirror)",
            file=sys.stderr,
        )
    return cif_files_by_name


def _download_and_split_templates(
    chain_templates: Dict[int, List[Tuple[str, Optional[str]]]],
    Ms: List[int],
    named_seqs: List[Tuple[str, str]],
    out_dir: str,
    host: str,
    ua: str,
    local_rcsb_database: Optional[str] = None,
) -> Dict[str, List[str]]:
    """Download/copy template CIFs and split per chain into each sequence dir.

    When ``local_rcsb_database`` is given, skip network download and read
    directly from the local RCSB mirror (divided PDB layout:
    ``{db}/{id[1:3]}/pdb{id}.ent.gz``); output format is still CIF.

    Returns ``{seq_name: [cif_path, ...]}``.
    """
    cif_files_by_name: Dict[str, List[str]] = {
        name: [] for name, _ in named_seqs
    }
    # Collect all unique PDB IDs
    all_pdbs: set = set()
    for entries in chain_templates.values():
        for pdb_id, _ in entries:
            all_pdbs.add(pdb_id.lower())
    if not all_pdbs:
        return cif_files_by_name

    if local_rcsb_database:
        return _split_templates_from_local(
            chain_templates, Ms, named_seqs, out_dir, local_rcsb_database
        )

    pdb_list = sorted(all_pdbs)
    total = len(pdb_list)
    print(
        f"  [->] downloading templates: {total} PDB(s) (RCSB)",
        file=sys.stderr,
    )

    cache = os.path.join(out_dir, ".template_cache")
    os.makedirs(cache, exist_ok=True)

    # Download each CIF from RCSB
    downloaded = 0
    failed = 0
    rcsb_url = "https://files.rcsb.org/download"
    for pdb_id in pdb_list:
        dst = os.path.join(cache, f"{pdb_id}.cif")
        if os.path.isfile(dst):
            downloaded += 1
            continue
        url = f"{rcsb_url}/{pdb_id}.cif"
        ok = False
        for attempt in range(3):
            try:
                req = Request(url, headers={"User-Agent": ua})
                with urlopen(req, timeout=120) as resp:
                    with open(dst, "wb") as f:
                        while True:
                            chunk = resp.read(8192)
                            if not chunk:
                                break
                            f.write(chunk)
                # Validate that it is a real CIF (contains a data_ line)
                with open(dst) as f:
                    first = f.read(200)
                if "data_" in first:
                    ok = True
                    break
                else:
                    os.remove(dst)
                    raise ValueError("not a valid CIF file")
            except Exception as e:
                if attempt < 2:
                    print(
                        f"    [!] {pdb_id} download failed "
                        f"(attempt {attempt + 1}/3): {e}",
                        file=sys.stderr,
                    )
                    time.sleep(3)
        if ok:
            downloaded += 1
        else:
            failed += 1
        # Progress
        done = downloaded + failed
        if done % max(1, total // 10) == 0 or done == total:
            print(
                f"    [{done}/{total}] downloaded {downloaded}, failed {failed}",
                file=sys.stderr,
            )

    # For each sequence extract its chains from the downloaded CIFs
    chain_downloaded = 0
    for name, _seq, m_list in _sequence_ms(named_seqs, Ms):
        relevant_ms = [M for M in m_list if M in chain_templates]
        if not relevant_ms:
            continue
        tpl_dir = os.path.join(out_dir, name, "unpaired", "templates")
        os.makedirs(tpl_dir, exist_ok=True)
        files_for_name = cif_files_by_name.setdefault(name, [])
        chain_count = 0
        for M in relevant_ms:
            for pdb_id, chain in chain_templates[M]:
                cif_name = f"{pdb_id}.cif"
                src = os.path.join(cache, cif_name)
                if not os.path.isfile(src):
                    continue
                if chain:
                    dst = os.path.join(tpl_dir, f"{pdb_id}_{chain}.cif")
                    if _extract_chain_from_cif(src, chain, dst):
                        chain_count += 1
                        if dst not in files_for_name:
                            files_for_name.append(dst)
                else:
                    dst = os.path.join(tpl_dir, cif_name)
                    with open(src) as f_in:
                        content = f_in.read()
                    with open(dst, "w") as f_out:
                        f_out.write(content)
                    chain_count += 1
                    if dst not in files_for_name:
                        files_for_name.append(dst)
        chain_downloaded += chain_count
        if chain_count > 0:
            print(
                f"    [ok] {name}: {chain_count} template(s) -> {tpl_dir}",
                file=sys.stderr,
            )

    shutil.rmtree(cache, ignore_errors=True)
    if chain_downloaded > 0:
        print(
            f"  [ok] templates: {chain_downloaded} CIF(s) (split per chain)",
            file=sys.stderr,
        )
    return cif_files_by_name


# ── Templates (pdb70.m8 -> per-sequence dirs + structures) ──
def _handle_templates(
    tmp_dir: str,
    out_dir: str,
    Ms: List[int],
    named_seqs: List[Tuple[str, str]],
    host: str,
    ua: str,
    local_rcsb_database: Optional[str],
    fetch_templates: bool = True,
) -> TemplateMetadata:
    """Parse ``pdb70.m8`` from the tar -> per-sequence ``pdb70.m8`` + templates.

    Note: only the unpaired (msa) ticket attaches ``pdb70.m8``; the pair
    ticket does not perform template search (matching ColabFold: with
    pairing enabled, ``use_templates=False``).

    ``pdb70.m8`` is returned by the server (kept verbatim and split per
    chain); only the template structures (CIF) require fetching. With
    ``fetch_templates=False`` ``pdb70.m8`` is still distributed, but
    structure fetching (RCSB download / local mirror read) is skipped.

    Returns
    -------
    dict
        Per sequence name: ``{"m8_files": [...], "cif_files": [...],
        "hit_count": int}``. Empty dict when no ``pdb70.m8`` is present.
    """
    m8_path = os.path.join(tmp_dir, "pdb70.m8")
    if not os.path.isfile(m8_path):
        return {}

    chain_templates: Dict[int, List[Tuple[str, Optional[str]]]] = {}
    chain_m8_lines: Dict[int, List[str]] = {}
    with open(m8_path) as f:
        for line in f:
            line = line.rstrip()
            if not line:
                continue
            parts = line.split()
            if len(parts) >= 4:
                try:
                    M = int(parts[0])
                except ValueError:
                    continue
                target = parts[1]
                chain: Optional[str] = None
                pdb_id = target
                if "_" in target:
                    pdb_id, chain = target.split("_", 1)
                chain_templates.setdefault(M, []).append((pdb_id, chain))
                chain_m8_lines.setdefault(M, []).append(line)

    total_hits = sum(len(v) for v in chain_templates.values())
    print(
        f"  [->] template search: {total_hits} hit(s)",
        file=sys.stderr,
    )
    if not fetch_templates:
        print(
            "  [-] fetch_templates=False: skipping template structure fetch "
            "(keeping pdb70.m8 only)",
            file=sys.stderr,
        )

    metadata: TemplateMetadata = {
        name: {"m8_files": [], "cif_files": [], "hit_count": 0}
        for name, _ in named_seqs
    }

    # Keep raw pdb70.m8 verbatim and split per chain into pdb70_N.m8
    # (multiple chains -> pdb70_0.m8, ...; single chain -> raw pdb70.m8 only)
    for name, _seq, m_list in _sequence_ms(named_seqs, Ms):
        seq_dir = os.path.join(out_dir, name, "unpaired")
        os.makedirs(seq_dir, exist_ok=True)
        meta = metadata[name]
        raw_dst = os.path.join(seq_dir, "pdb70.m8")
        shutil.copy2(m8_path, raw_dst)
        meta["m8_files"].append(raw_dst)

        if len(m_list) > 1:
            for i, M in enumerate(m_list):
                lines_out = chain_m8_lines.get(M, [])
                if not lines_out:
                    continue
                m8_out = os.path.join(seq_dir, f"pdb70_{i}.m8")
                with open(m8_out, "w") as f:
                    for raw_line in lines_out:
                        f.write(raw_line + "\n")
                meta["m8_files"].append(m8_out)

        meta["hit_count"] = sum(
            len(chain_m8_lines.get(M, [])) for M in m_list
        )

    if fetch_templates:
        cif_map = _download_and_split_templates(
            chain_templates,
            Ms,
            named_seqs,
            out_dir,
            host,
            ua,
            local_rcsb_database=local_rcsb_database,
        )
        for name, cif_files in cif_map.items():
            if name in metadata:
                metadata[name]["cif_files"] = list(cif_files)

    return metadata
