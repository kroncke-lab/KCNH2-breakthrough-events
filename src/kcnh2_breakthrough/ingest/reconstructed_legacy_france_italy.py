#!/usr/bin/env python3
"""Reconstructed check: France and Italy rows of the archived four-site combined file (input key
legacy_combined_fr_it), which the treatment-cohort build (step 02) reads.

The code that wrote the archived file was never committed. This reconstruction uses today's CohortCombiner with two
later additions switched off (time-origin alignment, variant-label corrections) and the 40 original columns:

  France rows = the France processed file (input key france_processed; step 00e), passed through unchanged because it
                is already in the harmonised layout.
  Italy rows  = MilanItalyCohortProcessor on the Italy workbook (input key milan_workbook; sheet Foglio1), then
                CohortCombiner.harmonize_italy.
  Japan, USA  = the archived Japan overlay (input key japan_overlay_legacy) and the USA processed file (usa_processed).
                They are built even though the v2.1 build reads only France and Italy: pandas chooses each column's
                type across all four sites, and that decides how numbers print (0 or 0.0). Their values do not
                reproduce the archived rows exactly; the live chain does not read them.

Result: the France and Italy lines are text-identical to those of the archived file, and the v2.1 cohort files built
from the reconstruction (all four sites) are byte-identical to those built from the archived file.

Usage (repository root):
  python pipeline/00_check_legacy_france_italy.py --output data/processed/legacy_combined_reconstructed.csv
  [--check]   compare the France and Italy lines with the configured legacy_combined_fr_it file
"""
from __future__ import annotations

import argparse
import contextlib
import io
import sys
import tempfile
from pathlib import Path

import pandas as pd

from kcnh2_breakthrough import inputs
from kcnh2_breakthrough.harmonise.combine import CohortCombiner
from kcnh2_breakthrough.ingest.milan import MilanItalyCohortProcessor

LATER_COLUMNS = {"treatment_before_mayo", "time_zero_source"}


def legacy_columns() -> list[str]:
    """Columns of the archived combined file (the standard columns without those added later)."""
    return [c for c in CohortCombiner.STANDARD_COLUMNS if c not in LATER_COLUMNS]


def italy_processed(milan: Path) -> pd.DataFrame:
    """Processed Italian table from the Italian workbook."""
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        (base / milan.name).symlink_to(milan.resolve())
        proc = MilanItalyCohortProcessor(base, revised_filename=milan.name, revised_sheet="Foglio1")
        path = proc.save_processed(proc.process(), timestamp="tmp")
        return pd.read_csv(path)  # round-trip through CSV, as the processed file was


def build(france_processed: Path, milan: Path, japan_integrated: Path, usa_processed: Path) -> pd.DataFrame:
    """Rebuild the archived four-site combined file from the processed site files."""
    cols = legacy_columns()
    cc = CohortCombiner()
    parts = [pd.read_csv(france_processed)[cols]]
    with contextlib.redirect_stdout(io.StringIO()):
        parts.append(cc.harmonize_italy(italy_processed(milan))[cols])
        parts.append(cc.harmonize_japan(pd.read_csv(japan_integrated, low_memory=False))[cols])
        parts.append(cc.harmonize_usa(pd.read_csv(usa_processed))[cols])
    return pd.concat(parts, ignore_index=True)


def site_lines(path: Path, sites=("france", "italy")) -> list[str]:
    """Lines of a combined CSV that belong to the given sites."""
    import csv

    lines = path.read_text(encoding="utf-8").splitlines()
    col = next(csv.reader([lines[0]])).index("cohort")
    return [lines[0]] + [ln for ln in lines[1:] if next(csv.reader([ln]))[col] in sites]


def main() -> None:
    """Rebuild the French and Italian rows of the archived combined file and check them against the frozen copy."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--france-italy-only", action="store_true", help="write only the France and Italy rows")
    p.add_argument("--check", action="store_true", help="France and Italy lines must equal the configured archived file's")
    a = p.parse_args()
    out = build(inputs.path("france_processed"), inputs.path("milan_workbook"), inputs.path("japan_overlay_legacy"),
                inputs.path("usa_processed"))
    if a.france_italy_only:
        out = out[out["cohort"].isin(["france", "italy"])]
    a.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.output, index=False)
    print(f"wrote {a.output} ({len(out)} rows; reconstructed)")
    if a.check:
        if site_lines(a.output) != site_lines(inputs.path("legacy_combined_fr_it")):
            raise ValueError("Reconstructed France/Italy lines differ from the archived file")
        print("verified: France and Italy lines equal the archived file's")


if __name__ == "__main__":
    main()
