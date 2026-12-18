"""Step 00b: read the USA (Mayo Clinic) workbook into a processed site table."""
from __future__ import annotations

import argparse
from pathlib import Path

from kcnh2_breakthrough import inputs
from kcnh2_breakthrough.ingest.mayo import USAMayoCohortProcessor


def parse_args() -> argparse.Namespace:
    """Command-line options; the default source is the USA workbook of the input configuration."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base_dir", nargs="?", type=Path,
                        help="Base directory containing source Excel workbooks (default: that of mayo_workbook_probands)")
    parser.add_argument("data_filename", nargs="?",
                        help="Filename of the data collection sheet (default: the configured mayo_workbook_probands)")
    parser.add_argument(
        "--data-sheet",
        default="Indel and Missense KCNH2",
        help="Worksheet name (or index) for the data workbook",
    )
    parser.add_argument(
        "--output-subdir",
        default="processed",
        help="Directory (within base_dir) for processed CSV output",
    )
    parser.add_argument(
        "--timestamp",
        help="Optional timestamp override for the output filename (default: today)",
    )
    args = parser.parse_args()
    if args.base_dir is None or args.data_filename is None:
        default = inputs.path("mayo_workbook_probands")
        args.base_dir = args.base_dir or default.parent
        args.data_filename = args.data_filename or default.name
    return args


def main() -> None:
    """Step 00b: write the processed USA table."""
    args = parse_args()
    processor = USAMayoCohortProcessor(
        args.base_dir,
        revised_filename=args.data_filename,  # Using revised_filename parameter for the single data file
        output_subdir=args.output_subdir,
        revised_sheet=args.data_sheet,
    )
    df = processor.process()
    output_path = processor.save_processed(df, timestamp=args.timestamp)
    print(f"Saved processed dataset to {output_path}")


if __name__ == "__main__":
    main()
