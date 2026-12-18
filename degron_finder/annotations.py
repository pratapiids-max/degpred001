"""Online annotation providers: UniProt PTMs/ubiquitination sites and PDB chain mapping.

Fetches phosphorylation, acetylation, hydroxylation, and K-GlyGly ubiquitination
site evidence from the UniProt REST API (free, no key), resolves PyMOL object
names that look like PDB IDs to UniProt accessions via the RCSB data API, and
caches all responses locally. Every network call is failure-tolerant: offline
use degrades to empty annotations plus a warning, never an exception.

Tags use the same vocabulary as `load_ptms_from_file` / `requires_ptm`:
PHOSPHO, ACETYL, HYDROXY, plus UBIQUITINATION for K-GlyGly sites.
"""
from __future__ import annotations

import json
import os
import re
import time
import urllib.error
import urllib.request
from typing import Any, Dict, List, Optional, Set, Tuple

UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/{acc}.json"
RCSB_ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{pdb}"
RCSB_ENTITY_URL = "https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{eid}"
PDB_ID_RE = re.compile(r"^[0-9][A-Za-z0-9]{3}$")

DEFAULT_TIMEOUT = 20.0


def cache_dir() -> str:
    base = os.environ.get("DEGRONFINDER_CACHE", os.path.join(os.path.expanduser("~"), ".degron_finder_cache"))
    path = os.path.join(base, "uniprot")
    os.makedirs(path, exist_ok=True)
    return path


def _http_json(url: str, timeout: float = DEFAULT_TIMEOUT) -> Optional[Dict[str, Any]]:
    try:
        req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "degron-finder"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.load(resp)
    except (urllib.error.URLError, OSError, json.JSONDecodeError):
        return None


def fetch_uniprot_json(acc: str, use_cache: bool = True, timeout: float = DEFAULT_TIMEOUT) -> Optional[Dict[str, Any]]:
    acc = acc.strip().split(".")[0].upper()
    if not acc:
        return None
    cache_path = os.path.join(cache_dir(), f"{acc}.json")
    if use_cache and os.path.exists(cache_path):
        try:
            with open(cache_path, "r", encoding="utf-8") as fh:
                return json.load(fh)
        except (OSError, json.JSONDecodeError):
            pass
    data = _http_json(UNIPROT_URL.format(acc=acc), timeout=timeout)
    if data is not None and use_cache:
        try:
            tmp = cache_path + f".tmp{time.time()}"
            with open(tmp, "w", encoding="utf-8") as fh:
                json.dump(data, fh)
            os.replace(tmp, cache_path)
        except OSError:
            pass
    return data


def _feature_resi(feature: Dict[str, Any]) -> Optional[str]:
    try:
        start = feature["location"]["start"]["value"]
        end = feature["location"]["end"]["value"]
    except (KeyError, TypeError):
        return None
    if start is None or end is None or start != end:
        return None
    return str(start)


def parse_uniprot_ptms(data: Optional[Dict[str, Any]]) -> Dict[str, Set[str]]:
    """Map UniProt features to PTM tags keyed by residue numbers (1-based)."""
    out: Dict[str, Set[str]] = {}
    if not data:
        return out
    for feature in data.get("features", []):
        ftype = feature.get("type", "")
        desc = (feature.get("description") or "")
        resi = _feature_resi(feature)
        if resi is None:
            continue
        if ftype == "Modified residue":
            if "Phospho" in desc:
                out.setdefault("PHOSPHO", set()).add(resi)
            elif "acetyl" in desc.lower():
                out.setdefault("ACETYL", set()).add(resi)
            elif "hydroxy" in desc.lower():
                out.setdefault("HYDROXY", set()).add(resi)
        elif ftype == "Cross-link" and "Gly" in desc and "Lys" in desc:
            out.setdefault("UBIQUITINATION", set()).add(resi)
    return out


def fetch_ptm_map(acc: str, use_cache: bool = True) -> Tuple[Dict[str, Set[str]], str]:
    """Return (ptm_map, warning). ptm_map is empty when the lookup fails."""
    data = fetch_uniprot_json(acc, use_cache=use_cache)
    if data is None:
        return {}, f"UniProt lookup failed for '{acc}' (offline or unknown accession)"
    parsed = parse_uniprot_ptms(data)
    if not parsed:
        return {}, f"UniProt returned no PTM/cross-link features for '{acc}'"
    return parsed, ""


def pdb_to_uniprot(pdb_id: str, use_cache: bool = True) -> Tuple[Dict[str, str], str]:
    """Map PDB auth chains to UniProt accessions via the RCSB data API."""
    pdb_id = pdb_id.strip().lower()
    if not PDB_ID_RE.match(pdb_id):
        return {}, f"'{pdb_id}' does not look like a PDB ID"
    cache_path = os.path.join(cache_dir(), f"pdb_{pdb_id}.json")
    if use_cache and os.path.exists(cache_path):
        try:
            with open(cache_path, "r", encoding="utf-8") as fh:
                return json.load(fh), ""
        except (OSError, json.JSONDecodeError):
            pass

    entry = _http_json(RCSB_ENTRY_URL.format(pdb=pdb_id))
    if not entry:
        return {}, f"RCSB lookup failed for PDB '{pdb_id}'"
    entity_ids = entry.get("rcsb_entry_container_identifiers", {}).get("polymer_entity_ids") or []
    mapping: Dict[str, str] = {}
    for eid in entity_ids:
        entity = _http_json(RCSB_ENTITY_URL.format(pdb=pdb_id, eid=eid))
        if not entity:
            continue
        accs = [
            align.get("reference_database_accession")
            for align in entity.get("rcsb_polymer_entity_align", [])
            if (align.get("reference_database_name") or "").lower() == "uniprot"
        ]
        acc = next((a for a in accs if a), None)
        if not acc:
            continue
        for auth in entity.get("rcsb_polymer_entity_container_identifiers", {}).get("auth_asym_ids") or []:
            mapping[str(auth)] = acc
    if not mapping:
        return {}, f"No UniProt mapping found for PDB '{pdb_id}'"
    if use_cache:
        try:
            tmp = cache_path + f".tmp{time.time()}"
            with open(tmp, "w", encoding="utf-8") as fh:
                json.dump(mapping, fh)
            os.replace(tmp, cache_path)
        except OSError:
            pass
    return mapping, ""


def merge_ptm_maps(base: Dict[str, Set[str]], extra: Dict[str, Set[str]]) -> Dict[str, Set[str]]:
    merged: Dict[str, Set[str]] = {k: set(v) for k, v in base.items()}
    for tag, resis in extra.items():
        merged.setdefault(tag, set()).update(resis)
    return merged


def annotate_object(
    obj: str,
    chain: str = "",
    uniprot_acc: str = "",
    use_cache: bool = True,
) -> Tuple[Dict[str, Set[str]], Set[str], List[str]]:
    """Resolve a PyMOL object/chain to UniProt annotations.

    Returns (ptm_map, ubiquitination_sites, warnings). ptm_map excludes the
    UBIQUITINATION tag (returned separately so callers can treat evidence of
    ubiquitination differently from PTMs required by motifs).
    """
    warnings: List[str] = []
    acc = uniprot_acc.strip()
    if not acc:
        pdb_match = PDB_ID_RE.match(obj.strip())
        if pdb_match:
            mapping, warn = pdb_to_uniprot(pdb_match.group(0), use_cache=use_cache)
            if warn:
                warnings.append(warn)
            acc = mapping.get(chain) or (next(iter(mapping.values())) if len(mapping) == 1 else "")
            if not acc and mapping:
                warnings.append(f"Multiple chains map to {sorted(set(mapping.values()))}; pass uniprot_acc explicitly")
        else:
            warnings.append(f"'{obj}' is not a PDB ID; pass uniprot_acc to enable annotation")
    if not acc:
        return {}, set(), warnings

    ptm_map, warn = fetch_ptm_map(acc, use_cache=use_cache)
    if warn:
        warnings.append(warn)
    ubi = ptm_map.pop("UBIQUITINATION", set())
    return ptm_map, ubi, warnings
