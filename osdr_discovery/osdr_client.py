"""Minimal stdlib client for NASA Open Science Data Repository (OSDR) public REST API."""
from __future__ import annotations

import json
import urllib.parse
import urllib.request
from typing import Any, Dict, List

OSDR_SEARCH_URL = "https://osdr.nasa.gov/osdr/data/search"
OSDR_META_URL = "https://osdr.nasa.gov/osdr/data/osd/meta/{osd_id}"


def search_osdr_studies(term: str, size: int = 5, timeout: int = 12) -> List[Dict[str, Any]]:
    params = urllib.parse.urlencode({"term": term, "from": 0, "size": size, "type": "cgene"})
    req = urllib.request.Request(f"{OSDR_SEARCH_URL}?{params}", headers={"User-Agent": "NASA-OSDR-Discovery/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        data = json.loads(r.read().decode("utf-8"))
    hits = ((data.get("hits") or {}).get("hits")) or []
    out: List[Dict[str, Any]] = []
    for h in hits:
        src = h.get("_source") or {}
        org = src.get("organism") or src.get("Organism") or ""
        out.append({
            "accession": src.get("Accession") or h.get("_id"),
            "title": src.get("Study Title") or "",
            "organism": org,
            "assay": src.get("Study Assay Technology Type") or "",
        })
    return out


def fetch_study_metadata(osd_id: str, timeout: int = 12) -> Dict[str, Any]:
    clean = str(osd_id).upper().replace("OSD-", "").strip()
    if not (clean.isascii() and clean.isdigit()):
        raise ValueError(f"Invalid OSD study id: {osd_id!r} (expected digits, e.g. 'OSD-903')")
    req = urllib.request.Request(OSDR_META_URL.format(osd_id=clean), headers={"User-Agent": "NASA-OSDR-Discovery/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))
