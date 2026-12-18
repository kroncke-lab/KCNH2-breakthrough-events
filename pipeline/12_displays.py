"""Step 12: write the public aggregate release from the outputs of step 11b, then render every display item
(Tables 1, 2, S1-S3; Figures 1-3, S1-S5), the legends, the table notes and the review PDF from that release alone.

Usage: python pipeline/12_displays.py
Outputs: results/documented_treatment_v2.13/public_aggregates/ (the files to publish, with MANIFEST.json) and
results/documented_treatment_v2.13/displays/ (png/, pdf/, legends.md, legends.json, tables.json, numbers_check.md,
KCNH2_display_items.pdf).
"""
import os
from pathlib import Path

from kcnh2_breakthrough.figures import displays
from kcnh2_breakthrough.figures.aggregates import export
from kcnh2_breakthrough.paths import REPO

RELEASE = REPO / "results/documented_treatment_v2.13"

if __name__ == "__main__":
    public = export(RELEASE / "figure_data", RELEASE / "public_aggregates")
    fonts = [Path(p) for p in os.environ.get("KCNH2_FONT_DIRS", "").split(os.pathsep) if p]
    written = displays.render(public, RELEASE / "displays", "all", fonts)
    print("aggregate release:", public)
    print("display items:", RELEASE / "displays", written)
