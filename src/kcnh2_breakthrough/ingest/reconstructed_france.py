#!/usr/bin/env python3
"""Step 00e (reconstructed): the France processed file (input key france_processed) from the France events return
(input key bichat_events).

No original code for this file survives. The three steps below were reconstructed by comparing the frozen file
with the site return and with two dated snapshots of the same file; each step is an observed fact about those files,
and the output equals the frozen file byte for byte. The site returned the workbook already in the harmonised column
layout of CohortCombiner.STANDARD_COLUMNS (early version) plus the column 'qtc_after médication'.

  Step A: pandas.read_excel of the first sheet. The workbook repeats the header 'med_2_name' four times; pandas names
          the copies med_2_name.1 to med_2_name.3.
  Step B: drop those copies; drop rows whose duration_bblock_to_event_censoring is negative (event or follow-up before
          the beta-blocker start).
  Step C: qtc_on_bb = numeric 'qtc_after médication'; qtc = qtc_on_bb, else numeric qtc_baseline;
          qtc_source = on_bb / baseline / missing.

Usage (repository root):
  python pipeline/00_check_france_processed.py                # writes or verifies the configured file
  python pipeline/00_check_france_processed.py --output X.csv [--stage A|B|C]
Without --output the configured france_processed file is written when absent; when present it must be identical
(the step then verifies the frozen input and leaves it untouched).
"""
from __future__ import annotations

import argparse
import hashlib
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from kcnh2_breakthrough import inputs

DUPLICATE_COPIES = ["med_2_name.1", "med_2_name.2", "med_2_name.3"]
ON_BB_COLUMN = "qtc_after médication"


def stage_a(xlsx: Path) -> pd.DataFrame:
    """Step A: read the first sheet of the French return."""
    return pd.read_excel(xlsx, sheet_name=0)


def stage_b(df: pd.DataFrame) -> pd.DataFrame:
    """Step B: drop the duplicated column copies and rows with negative follow-up."""
    df = df.drop(columns=[c for c in DUPLICATE_COPIES if c in df.columns])
    duration = pd.to_numeric(df["duration_bblock_to_event_censoring"], errors="coerce")
    return df.loc[~(duration < 0)].copy()


def stage_c(df: pd.DataFrame) -> pd.DataFrame:
    """Step C: QTc on treatment where recorded, else the baseline QTc, with its source."""
    on_bb = pd.to_numeric(df[ON_BB_COLUMN], errors="coerce")
    baseline = pd.to_numeric(df["qtc_baseline"], errors="coerce")
    df["qtc"] = on_bb.fillna(baseline)
    df["qtc_on_bb"] = on_bb
    df["qtc_source"] = np.where(on_bb.notna(), "on_bb", np.where(baseline.notna(), "baseline", "missing"))
    return df


def build(xlsx: Path, stage: str = "C") -> pd.DataFrame:
    """Run steps A to C (or A to the given step) on the French return."""
    df = stage_a(xlsx)
    if stage in ("B", "C"):
        df = stage_b(df)
    if stage == "C":
        df = stage_c(df)
    return df


def sha(path: Path) -> str:
    """SHA-256 of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Step 00e: rebuild the processed French file and write it, or check it against the frozen copy."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--xlsx", type=Path, help="France events return (default: input key bichat_events)")
    p.add_argument("--output", type=Path, help="Write here instead of the configured france_processed file")
    p.add_argument("--stage", choices=["A", "B", "C"], default="C")
    a = p.parse_args()
    df = build(a.xlsx or inputs.path("bichat_events"), a.stage)
    if a.output:
        df.to_csv(a.output, index=False)
        print(f"wrote {a.output} ({len(df)} rows)")
        return
    target = inputs.path("france_processed", verify=False)
    target.parent.mkdir(parents=True, exist_ok=True)
    # Stage next to the target: Path.replace cannot move a file across file systems (/tmp is often another one).
    with tempfile.TemporaryDirectory(prefix=".france-build-", dir=target.parent) as tmp:
        new = Path(tmp) / "france_processed.csv"
        df.to_csv(new, index=False)
        pin = inputs.sha256("france_processed")
        if pin and sha(new) != pin:
            raise ValueError("Reconstructed France processed file differs from its pinned SHA-256")
        if target.is_file():
            if sha(target) != sha(new):
                raise ValueError("Reconstructed France processed file differs from the file in place; use --output")
            print("verified: the reconstruction equals the France processed file byte for byte")
        else:
            new.replace(target)
            print(f"wrote the France processed file ({len(df)} rows)")


if __name__ == "__main__":
    main()
