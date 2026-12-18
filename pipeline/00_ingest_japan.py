"""Steps 00c and 00d: read a Japanese return into a processed site table."""
from __future__ import annotations

import argparse
from pathlib import Path

from kcnh2_breakthrough import inputs
from kcnh2_breakthrough.ingest.japan import JapanCohortProcessor, NOVEMBER_WORKBOOK

NOVEMBER = inputs.path("japan_return_november", verify=False)



def parse_args() -> argparse.Namespace:
    """Command-line options; the default source is the second Japanese return of the input configuration."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base_dir", nargs="?", type=Path, default=NOVEMBER.parent,
                        help="Directory containing the source workbooks (default: that of the configured November return)")
    parser.add_argument("data_filename", nargs="?", default=NOVEMBER.name,
                        help="Japan workbook filename (default: the configured November return, japan_return_november)")
    parser.add_argument("--input-key", help="Take the directory and file name from this input key of the private "
                        "configuration (for example japan_return_march) instead of the positional arguments")
    parser.add_argument(
        "--data-sheet",
        help="Override the worksheet selected for the workbook",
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
    if args.input_key:
        source = inputs.path(args.input_key)
        args.base_dir, args.data_filename = source.parent, source.name
    return args


def main() -> None:
    """Steps 00c and 00d: write the processed table of a Japanese return."""
    args = parse_args()
    processor = JapanCohortProcessor(
        args.base_dir,
        revised_filename=args.data_filename,
        output_subdir=args.output_subdir,
        revised_sheet=args.data_sheet,
    )
    df = processor.process()
    timestamp = args.timestamp or ("20261130" if Path(args.data_filename).name == NOVEMBER_WORKBOOK else None)
    output_path = processor.save_processed(df, timestamp=timestamp)
    print(f"Saved processed dataset to {output_path}")


if __name__ == "__main__":
    main()
