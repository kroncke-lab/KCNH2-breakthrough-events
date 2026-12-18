"""The log of every number printed in a display item, with the key it was read from (numbers_check.md)."""
from __future__ import annotations

import datetime as _dt

import numpy as np

WORDS = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine"}


def count_word(k: int) -> str:
    """A count as a word up to nine, as digits above."""
    return WORDS.get(int(k), str(k))


def long_date(iso: str) -> str:
    """ISO date (year-month-day) as day, month name and year."""
    d = _dt.date.fromisoformat(iso)
    return f"{d.day} {d.strftime('%B')} {d.year}"


class NumberLog:
    """Rows (display item, where, printed text, source key in display_values.json, source value)."""

    def __init__(self):
        self.rows = []

    def reset(self):
        """Start a new rendering."""
        self.rows = []

    def add(self, item, where, printed, source, value):
        """Record one printed value and return the printed text."""
        if isinstance(value, (float, np.floating)):
            shown = f"{float(value):.10g}"
        else:
            shown = str(value)
        self.rows.append((item if " " in item else item.replace("Figure", "Figure ").replace("Table", "Table "),
                          where, printed, source, shown))
        return printed

    def printed(self, item):
        """Printed texts logged for one display item."""
        return [r[2] for r in self.rows if r[0] == item]

    def markdown(self, order, qa=None, release=""):
        """numbers_check.md: every printed number with its source, in display order, and the typography check."""
        lines = [f"# Numbers check -- KCNH2 display items (release {release})", "",
                 "Every number printed in a table, figure, legend or table note, with the key of "
                 "`display_values.json` (aggregate release) it was read from. Written by the renderer from the same "
                 "values used to draw the display items.", ""]
        for item in order:
            rows = [r for r in self.rows if r[0] == item]
            if not rows:
                continue
            lines += [f"## {item}", "", "| Where | Printed | Source | Source value |", "| --- | --- | --- | --- |"]
            seen = set()
            for _, where, printed, source, value in rows:
                key = (where, printed, source)
                if key in seen:
                    continue
                seen.add(key)
                cell = lambda s: str(s).replace("|", "\\|").replace("\n", " ")
                lines.append(f"| {cell(where)} | {cell(printed)} | {cell(source)} | {cell(value)} |")
            lines.append("")
        if qa:
            lines += ["## Typography check", "", "Smallest font in each figure, scaled to a 6.5-inch printed width.", "",
                      "| Figure | Saved size (in) | Smallest font (pt) | At 6.5 in wide (pt) | Font |",
                      "| --- | --- | --- | --- | --- |"]
            for name, q in qa.items():
                lines.append(f"| {name.replace('Figure', 'Figure ')} | {q['width_in']:.2f} x {q['height_in']:.2f} | "
                             f"{q['min_font_pt']:.1f} | {q['min_printed_pt']:.1f} | {q['font']} |")
        return "\n".join(lines) + "\n"


LOG = NumberLog()
