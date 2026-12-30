"""Minimal stdlib client for NASA Open Science Data Repository (OSDR) public REST API."""
from __future__ import annotations

import json
import re
import urllib.parse
import urllib.request
from typing import Any, Dict, List

OSDR_SEARCH_URL = "https://osdr.nasa.gov/osdr/data/search"
OSDR_META_URL = "https://osdr.nasa.gov/osdr/data/osd/meta/{osd_id}"
_OSD_ID_RE = re.compile(r"^(?:OSD-)?([0-9]+)$", re.ASCII | re.IGNORECASE)


def search_osdr_studies(term: str, size: int = 5, timeout: int = 12) -> List[Dict[str, Any]]:
    if not isinstance(term, str) or not term.strip():
        raise ValueError("term must be a non-empty string")
    if isinstance(size, bool) or not isinstance(size, int) or not (1 <= size <= 1000):
        raise ValueError("size must be an integer between 1 and 1000")
    params = urllib.parse.urlencode({"term": term.strip(), "from": 0, "size": size, "type": "cgene"})
    req = urllib.request.Request(f"{OSDR_SEARCH_URL}?{params}", headers={"User-Agent": "NASA-OSDR-Discovery/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        data = json.loads(r.read().decode("utf-8"))
    hits = ((data.get("hits") or {}).get("hits")) or []
    out: List[Dict[str, Any]] = []
    for h in hits:
        src = h.get("_source") or {}
        org = src.get("organism") or src.get("Organism") or ""
        if isinstance(org, list):
            org = ", ".join(str(x) for x in org)
        out.append({
            "accession": src.get("Accession") or h.get("_id"),
            "title": src.get("Study Title") or "",
            "organism": str(org),
            "assay": src.get("Study Assay Technology Type") or "",
        })
    return out


def fetch_study_metadata(osd_id: str, timeout: int = 12) -> Dict[str, Any]:
    raw = str(osd_id or "").strip()
    m = _OSD_ID_RE.fullmatch(raw)
    if not m:
        raise ValueError(f"Invalid OSD study id: {osd_id!r} (expected e.g. 'OSD-903' or '903')")
    clean = m.group(1)
    req = urllib.request.Request(OSDR_META_URL.format(osd_id=clean), headers={"User-Agent": "NASA-OSDR-Discovery/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))
