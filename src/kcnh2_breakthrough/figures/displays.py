"""Step 12: the display items (Tables 1, 2, S1-S3; Figures 1-3, S1-S5), their legends and notes, and the review
PDF, rendered from the public aggregate release alone.

    python -m kcnh2_breakthrough.figures.displays export --figure-data <run>/figure_data --release <folder>
    python -m kcnh2_breakthrough.figures.displays render --aggregates <folder> --out <folder> [--what figures|all]
        [--figure2-style author_review|numbers]

`export` writes the aggregate release (figures/aggregates.py) from the outputs of step 11b. `render` reads only the
release folder and writes png/ and pdf/ (figures), legends.json, tables.json, numbers_check.md, figure_qa.json and,
with --what all, legends.md and the review PDF KCNH2_display_items.pdf. No model is fitted and no patient-level file
is read here. Figure 2 is drawn in the author-review style unless --figure2-style or KCNH2_FIGURE2_STYLE says
otherwise (display_figures.FIGURE2_STYLES).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

from kcnh2_breakthrough.figures import display_figures, display_tables, review_pdf
from kcnh2_breakthrough.figures.aggregates import Aggregates, export
from kcnh2_breakthrough.figures.numbers import LOG

# Article order (PI decision): main items in order of first citation, Figure 3 after Figure 2;
# supplementary items in ascending number, each figure followed by the table of the same number; Figure S5
# (exploratory QTc subgroup) last.
DISPLAY_ORDER = ["Table 1", "Table 2", "Figure 1", "Figure 2", "Figure 3", "Figure S1", "Table S1", "Figure S2",
                 "Table S2", "Figure S3", "Table S3", "Figure S4", "Figure S5"]
# Numbers quoted in the article text that no display item prints (display_values.json `text_values`).
TEXT_ITEM = "Article text"
TEXT_VALUES = (("sex_numeric", "sex"), ("qtc_per_10ms", "QTc"), ("peak_tail", "peak tail current loss"))


def log_text_values(A) -> None:
    """Log the article-text values of the release in numbers_check.md (P values printed as in the tables)."""
    ph = A.values["text_values"]["proportional_hazards_primary"]
    for term, label in TEXT_VALUES:
        p = ph[f"{term}_p"]
        LOG.add(TEXT_ITEM, f"Proportional hazards of the primary model (Schoenfeld residuals), {label}",
                display_tables.fp(p), f"text_values.proportional_hazards_primary.{term}_p", p)


def render(aggregates: Path, out: Path, what: str = "all", font_dirs=(), figure2_style=None) -> dict:
    """Render the display items from an aggregate release folder into `out`; return the files written."""
    A = Aggregates(aggregates)
    out.mkdir(parents=True, exist_ok=True)
    LOG.reset()
    style = display_figures.resolve_figure2_style(figure2_style)
    qa = display_figures.render(A, out, font_dirs=font_dirs, figure2_style=style)
    legends = display_figures.legends(A, style)
    payload = {display_figures.FIG_ID[k]: dict(file=f"png/{k}.png", title=t, legend=text)
               for k, (t, text) in ((k, legends[k]) for k in display_figures.ORDER)}
    (out / "legends.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n")
    (out / "figure_qa.json").write_text(json.dumps(qa, indent=2) + "\n")
    tables = display_tables.render(A)
    (out / "tables.json").write_text(json.dumps(dict(release=A.release, tables=tables), indent=2,
                                                ensure_ascii=False) + "\n")
    log_text_values(A)
    (out / "numbers_check.md").write_text(LOG.markdown(DISPLAY_ORDER + [TEXT_ITEM], qa, A.release))
    written = dict(figures=sorted(str(p.relative_to(out)) for p in (out / "png").glob("*.png")))
    if what == "all":
        written["pdf"] = str(review_pdf.build(out, DISPLAY_ORDER, A.release, font_dirs).relative_to(out))
    return written


def main(argv=None) -> int:
    """Command line: export the aggregate release or render the display items from it."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    e = sub.add_parser("export", help="write the aggregate release from a run's figure_data/ folder")
    e.add_argument("--figure-data", type=Path, required=True)
    e.add_argument("--release", type=Path, required=True)
    r = sub.add_parser("render", help="render the display items from an aggregate release folder")
    r.add_argument("--aggregates", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--what", choices=["figures", "all"], default="all",
                   help="figures: figures, legends, tables.json and numbers_check.md; all: also the review PDF")
    r.add_argument("--fonts", type=Path, action="append", default=[], help="folder of TrueType fonts to register")
    r.add_argument("--figure2-style", choices=display_figures.FIGURE2_STYLES, default=None,
                   help="author_review (default; QTc per 50 ms, asterisks, no number columns) or numbers "
                        "(HR (95%% CI) columns, QTc per 10 ms); default from KCNH2_FIGURE2_STYLE")
    a = ap.parse_args(argv)
    if a.command == "export":
        print(export(a.figure_data, a.release))
        return 0
    fonts = a.fonts + [Path(p) for p in os.environ.get("KCNH2_FONT_DIRS", "").split(os.pathsep) if p]
    written = render(a.aggregates, a.out, a.what, fonts, a.figure2_style)
    print(f"display items from {a.aggregates} -> {a.out}: {', '.join(written['figures'])}"
          + (f"; {written['pdf']}" if "pdf" in written else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
