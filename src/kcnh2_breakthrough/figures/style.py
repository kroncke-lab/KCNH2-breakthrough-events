"""Figure style of the exploratory plots of step 03 (dataset/feature_merge_legacy.py); no display item uses it.

The display items (Tables 1, 2, S1-S3; Figures 1-3, S1-S5) are drawn by figures/display_figures.py and
figures/display_tables.py. This module keeps the colors, typography, line widths, marker sizes and HR-axis tick
conventions of the earlier plots, so that step 03 reproduces them.

Usage:

    from kcnh2_breakthrough.figures.style import (
        apply_default_style,
        COLORS,
        COHORT_COLORS,
        TERTILE_COLORS,
        forest_log_xticks,
        forest_xlim,
        SIGNIFICANT,
        NON_SIGNIFICANT,
    )
    apply_default_style()

The module deliberately has no side effects on import; ``apply_default_style``
must be called explicitly so individual scripts can opt out for diagnostic
plots.
"""
from __future__ import annotations

from typing import Iterable, Sequence

import re

import matplotlib as mpl
import numpy as np

# ---------------------------------------------------------------------------
# Master palette (Gate 4 commitment).
# ---------------------------------------------------------------------------
SIGNIFICANT = "#8B1A1A"            # deep crimson, used for significant rows
NON_SIGNIFICANT = "#6E6E6E"        # medium gray for non-significant rows
REFERENCE = "#000000"               # null/reference HR=1 line
SUPPORTING_BLUE = "#1F4E79"         # accent for ancillary annotations

COLORS = {
    "significant": SIGNIFICANT,
    "non_significant": NON_SIGNIFICANT,
    "reference": REFERENCE,
    "supporting": SUPPORTING_BLUE,
}

# ColorBrewer-derived colorblind-safe cohort palette. Same colors must be used
# for the same cohort in every figure where cohorts appear.
COHORT_COLORS = {
    "usa":    "#1F4E79",   # dark blue
    "italy":  "#2E7D32",   # green
    "japan":  "#C62828",   # red
    "france": "#6A3D9A",   # purple, distinct from USA blue
    "pooled": "#000000",   # black diamond for pooled estimates
}

# Sequential warm palette for peak-tail dysfunction tertiles.
# Low dysfunction (near WT) -> warm yellow; High dysfunction -> dark red.
TERTILE_COLORS = {
    "low":    "#FEE08B",
    "medium": "#F46D43",
    "high":   "#A50026",
}

# Convenience tuple in low->high order, matching the KM stratum order produced
# by ``survival_analysis_fixed.analyze_peak_tail_dysfunction_categories``.
TERTILE_COLORS_ORDERED = (
    TERTILE_COLORS["low"],
    TERTILE_COLORS["medium"],
    TERTILE_COLORS["high"],
)


# ---------------------------------------------------------------------------
# Matplotlib defaults.
# ---------------------------------------------------------------------------
MANUSCRIPT_FONTS = (("Arial", "arial"), ("Liberation Sans", "liberationsans"), ("Arimo", "arimo"))


def manuscript_font_family() -> str:
    """Arial (the manuscript font) when installed, else a metric-compatible substitute (Liberation Sans, Arimo).
    Never stops a build: without any of them matplotlib's sans-serif default is used, with a warning."""
    import warnings
    from pathlib import Path

    from matplotlib import font_manager

    for family, stem in MANUSCRIPT_FONTS:
        found = True
        for weight, style in (("normal", "normal"), ("bold", "normal"), ("normal", "italic")):
            props = font_manager.FontProperties(family=family, weight=weight, style=style)
            try:
                path = font_manager.findfont(props, fallback_to_default=False)
            except ValueError:
                found = False
                break
            if stem not in re.sub(r"[-_ ]", "", Path(path).stem.lower()):
                found = False
                break
        if found:
            return family
    warnings.warn("Neither Arial nor a metric-compatible substitute (Liberation Sans, Arimo) is installed; "
                  "figures use the default sans-serif font")
    return "sans-serif"


def apply_default_style() -> None:
    """Set matplotlib rcParams to journal-grade defaults.

    Idempotent: calling this multiple times leaves rcParams in the same state.
    """
    mpl.rcParams.update({
        # Typography matches the Arial manuscript; retain portable fallbacks.
        "font.family": "sans-serif",
        "font.sans-serif": [
            "Arial", "Helvetica Neue", "Helvetica", "Liberation Sans", "DejaVu Sans",
        ],
        "font.size": 10,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.labelsize": 11,
        "axes.labelweight": "bold",
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 9,
        "figure.titlesize": 13,
        "figure.titleweight": "bold",

        # Lines and markers.
        "lines.linewidth": 1.6,
        "lines.markersize": 7,
        "patch.linewidth": 0.8,

        # Axes and grid.
        "axes.linewidth": 0.9,
        "axes.edgecolor": "#444444",
        "axes.labelcolor": "#222222",
        "axes.titlecolor": "#222222",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.grid.axis": "x",
        "grid.color": "#CCCCCC",
        "grid.alpha": 0.5,
        "grid.linewidth": 0.5,

        # Saved figure quality.
        "figure.dpi": 120,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.facecolor": "white",
        "savefig.edgecolor": "white",
    })


# ---------------------------------------------------------------------------
# Forest-plot helpers.
# ---------------------------------------------------------------------------
def forest_log_xticks(values: Sequence[float]) -> list[float]:
    """Return canonical HR ticks restricted to the visible interval.

    The canonical ticks are evenly spaced on the log scale and chosen so that
    a reader can read off a hazard ratio without thinking. ``values`` is the
    set of HRs and CI bounds being plotted; we return the subset that is
    inside the [min, max] envelope.
    """
    canonical = (0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0)
    if not values:
        return list(canonical)
    finite = [v for v in values if v is not None and np.isfinite(v) and v > 0]
    if not finite:
        return list(canonical)
    lo, hi = min(finite), max(finite)
    return [t for t in canonical if 0.9 * lo <= t <= 1.1 * hi] or list(canonical)


def forest_xlim(values: Iterable[float], pad_factor: float = 1.15) -> tuple[float, float]:
    """Symmetric log-scale x-limits for a forest plot.

    Pads each side by ``pad_factor`` on the log axis so error bars do not
    abut the frame.
    """
    finite = [v for v in values if v is not None and np.isfinite(v) and v > 0]
    if not finite:
        return (0.5, 2.0)
    lo, hi = min(finite), max(finite)
    return (lo / pad_factor, hi * pad_factor)


def hr_p_label(hr: float, ci_lower: float, ci_upper: float, p: float) -> str:
    """Two-line annotation string used to the right of forest-plot rows."""
    line1 = f"{hr:.2f} [{ci_lower:.2f}-{ci_upper:.2f}]"
    if p < 0.001:
        line1 += " ***"
    elif p < 0.01:
        line1 += " **"
    elif p < 0.05:
        line1 += " *"
    if p < 0.001:
        line2 = "p < 0.001"
    elif p < 0.01:
        line2 = f"p = {p:.3f}"
    elif p < 0.05:
        line2 = f"p = {p:.3f}"
    else:
        line2 = f"p = {p:.2f}"
    return f"{line1}\n{line2}"


def color_for_p(p: float) -> str:
    """Standard significant/non-significant color rule used everywhere."""
    return SIGNIFICANT if (p is not None and np.isfinite(p) and p < 0.05) else NON_SIGNIFICANT
