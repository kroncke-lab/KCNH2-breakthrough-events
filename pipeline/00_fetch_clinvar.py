#!/usr/bin/env python3
"""Download a dated, public KCNH2 ClinVar snapshot. No patient data are transmitted.

The snapshot is an explicit input (key clinvar_snapshot), never silently refreshed during a rebuild. The analysis uses
the October 2026 snapshot committed as reference/clinvar_kcnh2_20261015.json.gz; this script writes a new one
to data/raw/features/clinvar_kcnh2_<date>.json.gz and never overwrites an existing file.
NCBI ESearch and ESummary retain accession versions, classification and review status.
"""
from __future__ import annotations

import argparse
import gzip
import json
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get(endpoint, **params):
    """Call an NCBI E-utilities endpoint for ClinVar and return the parsed JSON, retrying on network errors."""
    url = BASE + endpoint + ".fcgi?" + urlencode(dict(db="clinvar", retmode="json", **params))
    for attempt in range(5):
        try:
            with urlopen(url, timeout=90) as response:
                value = json.load(response)
            if "error" in value:
                raise RuntimeError(value["error"])
            return value
        except Exception:
            if attempt == 4:
                raise
            time.sleep(2 ** attempt)


def main():
    """Download every ClinVar record for KCNH2 and write a dated, gzipped snapshot (input key clinvar_snapshot)."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date", default="20261015")
    args = parser.parse_args()
    dest = ROOT / f"data/raw/features/clinvar_kcnh2_{args.date}.json.gz"
    if dest.exists():
        raise FileExistsError(f"Frozen snapshot already exists: {dest}")
    query = "KCNH2[gene]"
    search = get("esearch", term=query, retmax=10000)["esearchresult"]
    ids = search["idlist"]
    assert len(ids) == int(search["count"]), "Incomplete ESearch result"
    records = {}
    for start in range(0, len(ids), 200):
        time.sleep(.4)
        batch = ids[start:start + 200]
        result = get("esummary", id=",".join(batch))["result"]
        assert set(result["uids"]) == set(batch)
        for uid in batch:
            assert "error" not in result[uid], result[uid]
            records[uid] = result[uid]
        print(f"Retrieved {len(records)}/{len(ids)} records", flush=True)
    payload = dict(retrieved_utc=datetime.now(timezone.utc).isoformat(), query=query,
                   source=BASE, count=len(records), records=records)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(dest, "wt", encoding="utf-8") as handle:
        json.dump(payload, handle)
    print(dest)


if __name__ == "__main__":
    main()
