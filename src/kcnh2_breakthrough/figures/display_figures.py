"""Figures 1-3 and S1-S5 and their legends, drawn from the aggregate release only (no model is fitted here).

Every printed number is read from display_values.json (or the Kaplan-Meier grid file) through `Aggregates` and
logged with its key in numbers_check.md. Figure numbering of the article (order of first citation): Figure 2 =
multivariable models without and with current, Figure 3 = hazard ratio by site; Figure S2 = Kaplan-Meier in all
patients followed during treatment, Figure S3 = peak tail current versus trafficking, Figure S5 = Kaplan-Meier in
patients with QTc of 500 ms or less (exploratory). Layout coordinates are fixed for the
artwork; axis ranges widen only when a value falls outside them (synthetic data). Figure 2 has two styles (see
FIGURE2_STYLES): the design circulated to the authors (default) and the earlier design with number columns.
"""
from __future__ import annotations

import math
import os
import warnings
from pathlib import Path
from statistics import NormalDist

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, ticker, transforms
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, PathPatch, Rectangle
from matplotlib.text import Text
from matplotlib.textpath import TextPath
import numpy as np
from PIL import Image

from kcnh2_breakthrough.figures.aggregates import Aggregates
from kcnh2_breakthrough.figures.numbers import LOG, count_word, long_date
from kcnh2_breakthrough.paths import REPO

INK, SUB, RULE = "#1b2733", "#4e5d67", "#d4dce0"
RED, GOLD, BLUE = "#8b1a1a", "#b26724", "#2f6db5"
COLORS = {"High": "#981d25", "Middle": "#d35438", "Low": "#de895a"}
LABEL = {"High": "Upper", "Middle": "Middle", "Low": "Lower"}
SITES = ["france", "italy", "japan", "usa"]
SITE = {"france": "France", "italy": "Italy", "japan": "Japan", "usa": "USA"}
ASC = ["Low", "Middle", "High"]
BAND_HI, BAND_ZEBRA, GUIDE = "#f2f5f8", "#f8fafb", "#7b8a97"
SITE_GREY = "#596a7a"
OPEN_EDGE, OPEN_LINE = "#6e7780", "#8d969e"
EN, MINUS = "–", "−"
PRINT_WIDTH_IN = 6.5          # text width of a US Letter page with 1-inch margins
DPI = 300
HR_AXIS = "hazard ratio per 10 percentage points greater peak tail current loss (log scale)"
ORDER = ["Figure1", "Figure2", "Figure3", "FigureS1", "FigureS2", "FigureS3", "FigureS4", "FigureS5"]
FIG_ID = {"Figure1": "Figure 1", "Figure2": "Figure 2", "Figure3": "Figure 3", "FigureS1": "Figure S1",
          "FigureS2": "Figure S2", "FigureS3": "Figure S3", "FigureS4": "Figure S4", "FigureS5": "Figure S5"}
DV = "display_values.json"


# ----------------------------------------------------------------------------------------------- formatting
def hr_ci(r):
    """Hazard ratio with its 95% confidence interval, two decimals."""
    return f"{r['hr']:.2f} ({r['lower']:.2f}{EN}{r['upper']:.2f})"


def pfmt(p):
    """P < 0.001; three decimals below 0.05; two decimals otherwise (0.049 -> 0.049, 0.074 -> 0.07)."""
    if p < 0.001:
        return "P < 0.001"
    if p < 0.05:
        return f"P = {p:.3f}"
    return f"P = {p:.2f}"


def num3(x):
    """Three decimals with a typographic minus sign."""
    return f"{x:.3f}".replace("-", MINUS)


def log_range(default, values, pad=1.25):
    """The default axis range of a log-scale forest plot, widened only if a value falls outside it."""
    lo, hi = default
    vmin, vmax = min(values), max(values)
    if lo < vmin and vmax < hi:
        return default
    return (min(lo, vmin / pad), max(hi, vmax * pad))


def lin_range(default, values, pad=0.02):
    """The default range of a linear axis, widened only if a value falls outside it."""
    lo, hi = default
    if lo < min(values) and max(values) < hi:
        return default
    return (min(lo, min(values) - pad), max(hi, max(values) + pad))


# -------------------------------------------------------------------------------------------------- fonts
# Liberation Sans 2.1.5 (SIL Open Font License 1.1), the font files of the published figures.
BUNDLED_FONTS = REPO / "fonts"
FONT_FILES = {}  # file name -> SHA-256 of the font files registered by choose_font; recorded in figure_qa.json


def use_bundled_font() -> bool:
    """Register the repository's Liberation Sans files in place of any installed copy, so that every machine
    draws the figures with the same font files. False when the folder is absent."""
    import hashlib
    files = sorted(BUNDLED_FONTS.glob("LiberationSans-*.ttf")) if BUNDLED_FONTS.is_dir() else []
    if not files:
        return False
    fm = font_manager.fontManager
    fm.ttflist = [entry for entry in fm.ttflist if entry.name != "Liberation Sans"]
    for ttf in files:
        fm.addfont(str(ttf))
        FONT_FILES[ttf.name] = hashlib.sha256(ttf.read_bytes()).hexdigest()
    fm._findfont_cached.cache_clear()
    return True


def choose_font(font_dirs=()):
    """The repository's Liberation Sans files (fonts/); else Arial if installed, else an installed Liberation Sans
    or Arimo (metric-compatible), else the matplotlib default."""
    FONT_FILES.clear()
    if use_bundled_font():
        return "Liberation Sans"
    try:
        path = font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
        if "arial" in Path(path).stem.lower():
            return "Arial"
    except ValueError:
        pass
    for folder in font_dirs:
        if folder and Path(folder).is_dir():
            for ttf in sorted(Path(folder).glob("*.ttf")):
                font_manager.fontManager.addfont(str(ttf))
    for family, stem in (("Liberation Sans", "liberation"), ("Arimo", "arimo")):
        try:
            path = font_manager.findfont(font_manager.FontProperties(family=family), fallback_to_default=False)
            if stem in Path(path).stem.lower():
                return family
        except ValueError:
            pass
    warnings.warn("Neither Arial nor Liberation Sans nor Arimo was found; using the matplotlib default font.")
    return matplotlib.rcParams["font.sans-serif"][0]


def apply_style(family):
    """Matplotlib settings of the article figures."""
    matplotlib.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [family, "DejaVu Sans"],
        "font.size": 10.5, "axes.labelsize": 11, "axes.labelweight": "bold",
        "xtick.labelsize": 10.5, "ytick.labelsize": 10.5, "legend.fontsize": 10.5,
        "axes.linewidth": 0.9, "axes.edgecolor": "#444444", "axes.labelcolor": "#222222",
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
        "lines.linewidth": 1.6, "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.facecolor": "white", "savefig.edgecolor": "white", "figure.dpi": 100,
    })


# --------------------------------------------------------------------------------------- shared drawing
def blended(fig, ax):
    """Transform with figure-fraction x and data y."""
    return transforms.blended_transform_factory(fig.transFigure, ax.transData)


def forest(fig, fid, rows, bounds, ticks, columns, headers, limits, *, size, xlabel,
           pooled_ref=None, divider_after=None, zebra=False, direction_labels=False,
           head_size=None, source_of=None):
    """Forest plot (highlight band, zebra rows, group rules, reference lines); rows are (label, values, colour, bold)."""
    left, right, y0, y1 = bounds
    head_size = head_size or size - .3
    limits = log_range(limits, [v for _, r, _, _ in rows if r is not None for v in (r["lower"], r["upper"])])
    # Row centres: a label on two lines gets a taller row so it never crowds its neighbours.
    heights = [1 + .55 * label.count("\n") for label, *_ in rows]
    ys = [0.0]
    for k in range(1, len(rows)):
        ys.append(ys[-1] + (heights[k - 1] + heights[k]) / 2)
    ax = fig.add_axes([left, y0, right - left, y1 - y0])
    ax.set_xscale("log")
    ax.set_xlim(limits)
    ax.set_ylim(ys[-1] + .45 * heights[-1], -.95)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.xaxis.set_minor_locator(ticker.NullLocator())
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(xlabel, size=size, labelpad=6)
    tr = blended(fig, ax)
    x_band0, x_band1 = columns[0] - .012, .985
    count = 0
    for i, (label, row, color, bold) in enumerate(rows):
        y, h = ys[i], heights[i]
        if bold and row is not None:
            ax.add_patch(Rectangle((x_band0, y - .44 * h), x_band1 - x_band0, .88 * h, facecolor=BAND_HI,
                                   edgecolor="none", transform=tr, zorder=0, clip_on=False))
            count = 0
        elif row is None:
            count = 0
            if i > 0:
                ax.plot([x_band0, x_band1], [y - .52, y - .52], color=RULE, lw=.6, transform=tr, clip_on=False)
        else:
            if zebra and count % 2 == 1:
                ax.add_patch(Rectangle((x_band0, y - .44 * h), x_band1 - x_band0, .88 * h, facecolor=BAND_ZEBRA,
                                       edgecolor="none", transform=tr, zorder=0, clip_on=False))
            count += 1
    ax.axvline(1.0, color="#4e5d67", lw=.95, ls="--", zorder=1)
    if pooled_ref is not None:
        ax.axvline(pooled_ref, color=GUIDE, lw=.9, ls=":", zorder=1)
    if divider_after is not None:
        yd = (ys[divider_after] + ys[divider_after + 1]) / 2
        ax.plot([x_band0, x_band1], [yd, yd], color=RULE, lw=.95, transform=tr, clip_on=False)
    for x, title, align in zip(columns, headers, ("left", "right", "left")):
        ax.text(x, -.88, title, transform=tr, ha=align, va="center", size=head_size, color=SUB, weight="bold")
    for i, (label, row, color, bold) in enumerate(rows):
        y = ys[i]
        if row is None:
            ax.text(columns[0], y, label, transform=tr, va="center", size=size, color=INK, weight="bold")
            continue
        ax.plot([row["lower"], row["upper"]], [y, y], lw=2.0 if bold else 1.75, color=color,
                solid_capstyle="round", zorder=2)
        ax.scatter(row["hr"], y, c=color, edgecolor="white", lw=.85, s=82 if bold else 40,
                   marker="D" if bold else "s", zorder=3)
        weight = "bold" if bold else "normal"
        counts = f"{row['events']}/{row['n']}"
        est = hr_ci(row)
        src = source_of(label) if source_of else label
        LOG.add(fid, f"row '{label.replace(chr(10), ' ')}' events/patients", counts, f"{src}.events, .n",
                f"{row['events']}/{row['n']}")
        LOG.add(fid, f"row '{label.replace(chr(10), ' ')}' HR (95% CI)", est, f"{src}.hr, .lower, .upper",
                f"{row['hr']:.6f}, {row['lower']:.6f}, {row['upper']:.6f}")
        for x, value, align in zip(columns, [label, counts, est], ["left", "right", "left"]):
            ax.text(x, y, value, transform=tr, va="center", ha=align, color=INK, size=size, weight=weight,
                    linespacing=1.1)
    if direction_labels:
        ax.annotate("← Lower risk", xy=(0, 0), xycoords="axes fraction", xytext=(0, -50),
                    textcoords="offset points", ha="left", va="top", size=size - 1, color=SUB)
        ax.annotate("Higher risk →", xy=(1, 0), xycoords="axes fraction", xytext=(0, -50),
                    textcoords="offset points", ha="right", va="top", size=size - 1, color=SUB)
    return ax


# ------------------------------------------------------- Figures 1, S2 and S5: Kaplan-Meier by thirds
KM_FIGURES = {"Figure1": "tertile_primary", "FigureS2": "tertile", "FigureS5": "qtc_subgroup"}


def km_figure(A: Aggregates, name: str):
    """Cumulative event probability by thirds of peak tail current loss, from the grid curves (Figures 1, S2, S5)."""
    v = A.values
    grouping = KM_FIGURES[name]
    s5 = name == "FigureS5"            # drawn with the exploratory subgroup panel's spacing (approved artwork)
    km = v["kaplan_meier"][grouping]
    key = f"kaplan_meier.{grouping}"
    horizon = v["definitions"]["km_display_horizon_years"]
    times = v["definitions"]["km_display_times_years"]
    curves = A.grid[A.grid.grouping.eq(grouping) & A.grid.year.le(horizon)]
    if sum(km["groups"][g]["risk"]["0"]["at_risk"] for g in ASC) != km["n"]:
        raise ValueError("numbers at risk at time 0 do not add up to the cohort")

    fig = plt.figure(figsize=(8.5, 5.45), facecolor="white")
    ax = fig.add_axes([.118, .385, .735, .585])
    ax.grid(axis="y", color=RULE, linewidth=.65)
    a, b = km["cutpoints_percent"][1:3]
    for val, lab in ((a, "lower cut point"), (b, "upper cut point")):
        LOG.add(name, f"legend key, {lab}", f"{val:.2f}%", f"{key}.cutpoints_percent", val)
    bounds = {"Low": f"≤{a:.2f}%", "Middle": f">{a:.2f}{EN}{b:.2f}%", "High": f">{b:.2f}%"}
    xlim = (-0.2, horizon + .3)
    max_upper, ends = 0.0, []
    for group in reversed(ASC):
        c = curves[curves.group.eq(group)].sort_values("year")
        x = c.year.to_numpy()
        surv, lo, hi = c.survival.to_numpy(), c.lower.to_numpy(), c.upper.to_numpy()
        inc = 100 * (1 - surv)
        r_h = 100 * (1 - km["groups"][group]["risk"][str(horizon)]["survival"])
        if not np.isclose(inc[-1], r_h):
            raise ValueError("grid curve and printed risk disagree at the horizon")
        ax.fill_between(x, 100 * (1 - hi), 100 * (1 - lo), step="post", color=COLORS[group], alpha=.14, lw=0)
        ax.step(x, inc, where="post", lw=2.35, color=COLORS[group], label=f"{LABEL[group]} third ({bounds[group]})")
        ax.scatter([float(horizon)], [r_h], color=COLORS[group], s=24, zorder=4)
        ends.append((group, r_h))
        max_upper = max(max_upper, (100 * (1 - lo)).max())
    ymax = max(45, np.ceil(max_upper / 5) * 5) + 5
    ax.set(xlim=xlim, ylim=(-.6, ymax))
    ax.set_xticks(times)
    ax.set_xlabel("Years of follow-up", labelpad=5, size=11.5)
    ax.yaxis.set_major_locator(ticker.MultipleLocator(10))
    ax.yaxis.set_major_formatter(ticker.PercentFormatter(xmax=100, decimals=0))
    ax.set_ylabel("Cumulative probability of a first event", size=11.5)

    ends.sort(key=lambda t: t[1])
    placed = []
    for group, r_h in ends:
        gap = 3.4 * ymax / 50 if s5 else 3.4
        yy = r_h if not placed or r_h - placed[-1] >= gap else placed[-1] + gap
        placed.append(yy)
        txt = f"{r_h:.1f}%"
        LOG.add(name, f"{horizon}-year risk, {LABEL[group].lower()} third", txt,
                f"{key}.groups.{group}.risk.{horizon}.survival (100 x (1 - survival))",
                km["groups"][group]["risk"][str(horizon)]["survival"])
        ax.text(horizon + .42, yy, txt, color=COLORS[group], va="center", ha="left", size=11, weight="bold",
                clip_on=False)
    ax.text(horizon + .42, ymax * .985, f"{horizon}-year risk", color=SUB, va="top", ha="left", size=10,
            weight="bold", clip_on=False)

    leg = ax.legend(loc="upper left", frameon=False, fontsize=10.5, handlelength=2.4,
                    title="Peak tail current loss", title_fontsize=10.5, borderaxespad=.6)
    leg.get_title().set_fontweight("bold")
    if not s5:
        leg.get_title().set_color(INK)
    leg._legend_box.align = "left"
    fig.canvas.draw()
    bb = leg.get_window_extent().transformed(ax.transAxes.inverted())
    lr_txt = "Log-rank " + pfmt(km["logrank"]["p"])
    LOG.add(name, f"log-rank test ({horizon} years)", lr_txt, f"{key}.logrank.p", km["logrank"]["p"])
    if s5:                              # empty panel letter and label of the approved panel layout
        ax.text(-.135, 1.04, "", transform=ax.transAxes, size=14, weight="bold", color=INK, va="bottom")
        ax.text(-.06, 1.04, "", transform=ax.transAxes, size=11.5, weight="bold", color=INK, va="bottom")
    ax.text(bb.x0 + .012, bb.y0 - (.04 if s5 else .045), lr_txt, transform=ax.transAxes, ha="left", va="top", size=10.5,
            color=INK, weight="bold")

    rt = fig.add_axes([.118, .035, .735, .19], xlim=xlim, ylim=(-.45, 2.95))
    rt.axis("off")
    rt.plot([-.115, 1.0], [1.25, 1.25], color=RULE, lw=.8, transform=rt.transAxes, clip_on=False)
    rt.text(-.115, 1.05, "Number at risk", transform=rt.transAxes, weight="bold", size=10.5, color=INK)
    for yy, group in enumerate(ASC):
        rt.plot([-.050, -.024], [yy, yy], color=COLORS[group], lw=3.0, solid_capstyle="round",
                transform=rt.get_yaxis_transform(), clip_on=False)
        rt.text(-.062, yy, LABEL[group], ha="right", va="center", color=INK, weight="bold",
                transform=rt.get_yaxis_transform(), size=10.5)
        for year in times:
            n_at = km["groups"][group]["risk"][str(year)]["at_risk"]
            LOG.add(name, f"number at risk, {LABEL[group].lower()} third, year {year}", str(n_at),
                    f"{key}.groups.{group}.risk.{year}.at_risk", n_at)
            rt.text(year, yy, str(n_at), ha="center", va="center", size=10.5, color=INK)
    return fig


# -------------------------------------------------- Figure 2: multivariable forest without and with current
MULTIVARIABLE_ROWS = [
    ("age_per_10y", "Age at entry (per 10 years)"),
    ("sex_numeric", "Male sex"),
    ("qtc_per_10ms", "QTc (per {qtc} ms)"),
    ("pore", "Pore region (residues {pore})"),
    ("clinvar_binary", "ClinVar P/LP"),
    ("peak_tail", "Peak tail current loss\n(per 10 percentage points)"),
]
MV_MODELS = (("multivariable_without", "model without peak tail current"),
             ("multivariable_with", "model with peak tail current"))

# Renderer options of Figure 2. They change how the estimates are shown, never the estimates.
#   "author_review" (default): the design circulated to the authors -- no number columns, QTc drawn per 50 ms, an
#       asterisk on every term whose model-based 95% CI excludes 1 (two-sided Wald P < 0.05);
#   "numbers": the earlier design -- HR (95% CI) columns, QTc per 10 ms, no asterisks.
# Choose with `--figure2-style` (figures/displays.py) or the environment variable KCNH2_FIGURE2_STYLE.
# The aggregate release keeps QTc per 10 ms (term qtc_per_10ms). Per 50 ms the hazard ratio is exp(5 x coef) = HR ** 5
# and the 95% limits are exp(5 x (coef -/+ z x se)) = lower ** 5 and upper ** 5 (z = 1.959964); the P value is the
# same. numbers_check.md lists the values drawn, per 10 ms and per 50 ms.
FIGURE2_STYLES = ("author_review", "numbers")
FIGURE2_QTC_DISPLAY_MS = 50          # QTc increment drawn in the author_review style
QTC_RELEASE_MS = 10                  # increment of the term qtc_per_10ms in the release
MARKER_P = 0.05                      # asterisk when the model-based two-sided Wald P is below this
RENDERER_OPTIONS = {"FIGURE2_QTC_DISPLAY_MS": FIGURE2_QTC_DISPLAY_MS, "MARKER_P": MARKER_P}
Z95 = NormalDist().inv_cdf(.975)
ASTERISK_PT, ASTERISK_GAP_PT = 22.5, 6.0     # glyph size; gap from the end of the CI line to the asterisk
# Right edge of the drawing in the earlier design (end of the number columns), as a fraction of the figure width.
# The author_review style keeps it, so the page and the plot are where they were and the right of the page is blank.
FIGURE2_PAGE_RIGHT = .95206


def resolve_figure2_style(style=None):
    """The Figure 2 style: the argument, else KCNH2_FIGURE2_STYLE, else author_review."""
    style = style or os.environ.get("KCNH2_FIGURE2_STYLE") or "author_review"
    if style not in FIGURE2_STYLES:
        raise ValueError(f"Figure 2 style must be one of {FIGURE2_STYLES}, not {style!r}")
    return style


def figure2_qtc_ms(style):
    """QTc increment drawn in a Figure 2 style."""
    return FIGURE2_QTC_DISPLAY_MS if style == "author_review" else QTC_RELEASE_MS


def mv_shown(r, key, qtc_ms):
    """Hazard ratio, 95% limits and P of one term as drawn: QTc rescaled from per 10 ms to per `qtc_ms` ms."""
    if key != "qtc_per_10ms" or qtc_ms == QTC_RELEASE_MS:
        return dict(hr=r["hr"], lower=r["lower"], upper=r["upper"], p=r["p"])
    k = qtc_ms / QTC_RELEASE_MS
    out = dict(hr=r["hr"] ** k, lower=r["lower"] ** k, upper=r["upper"] ** k, p=r["p"])
    check = dict(hr=math.exp(k * r["coef"]), lower=math.exp(k * (r["coef"] - Z95 * r["se"])),
                 upper=math.exp(k * (r["coef"] + Z95 * r["se"])))
    for f, value in check.items():
        if not math.isclose(out[f], value, rel_tol=1e-9):
            raise ValueError(f"QTc per {qtc_ms} ms: {f} differs from exp({k:g} x (coef -/+ z x se))")
    return out


def mv_marked(r):
    """Asterisk rule: model-based two-sided Wald P < MARKER_P, checked against the 95% CI excluding 1."""
    marked = r["p"] < MARKER_P
    if marked != (r["lower"] > 1 or r["upper"] < 1):
        raise ValueError("P value and 95% CI disagree on the asterisk rule")
    return marked


def asterisk(ax, x, y, gid):
    """Bold asterisk right of a CI end (x, y in data units), its ink centred on the row; drawn as a path so that the
    PNG and the PDF place it identically."""
    prop = font_manager.FontProperties(family=matplotlib.rcParams["font.sans-serif"], weight="bold")
    path = TextPath((0, 0), "*", size=ASTERISK_PT, prop=prop)
    ink = path.get_extents()
    place = (transforms.Affine2D().translate(ASTERISK_GAP_PT - ink.x0, -(ink.y0 + ink.y1) / 2).scale(1 / 72)
             + ax.figure.dpi_scale_trans + transforms.ScaledTranslation(x, y, ax.transData))
    ax.add_patch(PathPatch(path, transform=place, facecolor="black", edgecolor="none", lw=0, clip_on=False,
                           zorder=4, gid=gid))


def multivariable_figure(A: Aggregates, style=None):
    """Mutually adjusted hazard ratios of the Figure 2 models (open: without current; filled: with current)."""
    name = "Figure2"
    style = resolve_figure2_style(style)
    numbers, qtc_ms = style == "numbers", figure2_qtc_ms(style)
    v = A.values
    coefs = {m: v["models"][m]["coefficients"] for m, _ in MV_MODELS}
    shown = {m: {k: mv_shown(r, k, qtc_ms) for k, r in coefs[m].items()} for m in coefs}
    base, full = shown["multivariable_without"], shown["multivariable_with"]
    pore = f"{v['definitions']['pore_residues'][0]}{EN}{v['definitions']['pore_residues'][1]}"
    fig = plt.figure(figsize=(8.5, 4.55), facecolor="white")
    n = len(MULTIVARIABLE_ROWS)
    limits = log_range((.28, 3.25), [r[k] for m in (base, full) for r in m.values() for k in ("lower", "upper")])
    ax = fig.add_axes([.375, .165, .265, .625])
    ax.set_xscale("log")
    ax.set_xlim(limits)
    ax.set_ylim(n - .4, -.6)
    ax.set_xticks([.3, .5, 1, 2, 3])
    ax.set_xticklabels(["0.3", "0.5", "1", "2", "3"])
    ax.xaxis.set_minor_locator(ticker.NullLocator())
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Adjusted hazard ratio (log scale)", size=11, labelpad=6)
    tr = blended(fig, ax)
    ax.axvline(1.0, color="#444444", lw=.9, ls="--", zorder=1)
    ax.plot([.03, .985], [n - 1.5, n - 1.5], color="#c8d0d6", lw=.8, transform=tr, clip_on=False)
    c_wo, c_w = .655, .825
    top = fig.transFigure.inverted().transform(ax.transData.transform((1, -.6)))[1]
    fig.text(.03, top + .035, "Predictor", ha="left", va="bottom", size=10.6, color=SUB, weight="bold")
    if numbers:
        fig.text(c_wo, top + .035, "Without peak\ntail current", ha="left", va="bottom", size=10.6, color=OPEN_EDGE,
                 weight="bold", linespacing=1.1)
        fig.text(c_w, top + .035, "With peak\ntail current", ha="left", va="bottom", size=10.6, color=INK,
                 weight="bold", linespacing=1.1)
    else:                                   # blank spacer: the page of the earlier design (FIGURE2_PAGE_RIGHT)
        fig.add_artist(Rectangle((FIGURE2_PAGE_RIGHT - .001, top), .001, .001, transform=fig.transFigure, fill=False,
                                 edgecolor="none", lw=0))
    for i, (key, label) in enumerate(MULTIVARIABLE_ROWS):
        label = label.format(pore=pore, qtc=qtc_ms)
        is_pt = key == "peak_tail"
        ax.text(.03, i, label, transform=tr, ha="left", va="center", size=10.6,
                weight="bold" if is_pt else "normal", color=INK, linespacing=1.1)
        flat = label.replace("\n", " ")
        if not is_pt:
            rb = base[key]
            ax.plot([rb["lower"], rb["upper"]], [i - .15, i - .15], color=OPEN_LINE, lw=1.6, zorder=2,
                    gid=f"ci:multivariable_without:{key}")
            ax.scatter(rb["hr"], i - .15, facecolor="white", edgecolor=OPEN_EDGE, lw=1.3, s=38, marker="o", zorder=3,
                       gid=f"hr:multivariable_without:{key}")
            if numbers:
                ax.text(c_wo, i, hr_ci(rb), transform=tr, ha="left", va="center", size=10.6, color=OPEN_EDGE)
        elif numbers:
            ax.text(c_wo, i, EN, transform=tr, ha="left", va="center", size=10.6, color=OPEN_LINE)
        rf = full[key]
        y = i if is_pt else i + .15
        col = RED if is_pt else INK
        ax.plot([rf["lower"], rf["upper"]], [y, y], color=col, lw=2.2 if is_pt else 1.7, zorder=2,
                gid=f"ci:multivariable_with:{key}")
        ax.scatter(rf["hr"], y, color=col, edgecolor="white", lw=.7, s=72 if is_pt else 38,
                   marker="D" if is_pt else "s", zorder=3, gid=f"hr:multivariable_with:{key}")
        if numbers:
            ax.text(c_w, i, hr_ci(rf), transform=tr, ha="left", va="center", size=10.6,
                    weight="bold" if is_pt else "normal", color=INK)
        rows_y = {"multivariable_without": i - .15, "multivariable_with": y}
        for model, what in MV_MODELS:
            if key not in shown[model]:
                continue
            r, raw = shown[model][key], coefs[model][key]
            source = f"models.{model}.coefficients.{key}.hr, .lower, .upper"
            value = f"{raw['hr']:.6f}, {raw['lower']:.6f}, {raw['upper']:.6f}"
            if qtc_ms != QTC_RELEASE_MS and key == "qtc_per_10ms":
                k = qtc_ms // QTC_RELEASE_MS
                source += (f", each to the power {k} (per {qtc_ms} ms = exp({k} x coef), "
                           f"exp({k} x (coef -/+ {Z95:.6f} x se)))")
                value += f" per {QTC_RELEASE_MS} ms -> {r['hr']:.6f}, {r['lower']:.6f}, {r['upper']:.6f} per {qtc_ms} ms"
            LOG.add(name, f"{flat}, {what}" + ("" if numbers else " (drawn, not printed)"), hr_ci(r), source, value)
            if not numbers:
                marked = mv_marked(r)
                if marked:
                    asterisk(ax, r["upper"], rows_y[model], f"asterisk:{model}:{key}")
                LOG.add(name, f"asterisk, {flat}, {what}", "*" if marked else "none",
                        f"models.{model}.coefficients.{key}.p (asterisk if P < {MARKER_P}, i.e. 95% CI excludes 1)",
                        r["p"])
    handles = [
        Line2D([0], [0], color=OPEN_LINE, lw=1.6, marker="o", mfc="white", mec=OPEN_EDGE, mew=1.3, ms=6,
               label="Model without peak tail current"),
        Line2D([0], [0], color=INK, lw=1.7, marker="s", mfc=INK, mec="white", ms=6,
               label="Model with peak tail current"),
    ]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(.5, .965), ncol=2, frameon=False,
               fontsize=10.6, columnspacing=2.0, handlelength=2.0)
    return fig


# --------------------------------------------------------------------------- Figure 3: hazard ratio by site
def sites_figure(A: Aggregates):
    """All-sites and site-specific hazard ratios, with the reported site-interaction test."""
    f = A.values["fits"]
    fig = plt.figure(figsize=(8.5, 4.25), facecolor="white")
    rows = [("All sites", f["All sites"], INK, True)] + [(SITE[c], f[c], SITE_GREY, False) for c in SITES]
    keymap = {"All sites": "fits.All sites", **{SITE[c]: f"fits.{c}" for c in SITES}}
    forest(fig, "Figure3", rows, (.40, .735, .345, .905), [.5, 1, 2, 4], [.045, .345, .76],
           ["Cohort", "Events/patients", "HR (95% CI)"], (.39, 5.6), size=11, head_size=10.6,
           xlabel="Adjusted " + HR_AXIS, pooled_ref=f["All sites"]["hr"], divider_after=0,
           direction_labels=True, source_of=lambda lab: keymap[lab])
    p = A.values["interaction"]["reported"]["p"]
    txt = f"Interaction across sites, {pfmt(p)}"
    LOG.add("Figure3", "line under the plot", pfmt(p), "interaction.reported.p (likelihood ratio, site as covariate)", p)
    y = fig.axes[0].get_position().y0 - 74 / 72 / fig.get_figheight()     # 74 pt below the axis
    fig.text(.045, y, txt, ha="left", va="top", size=10.5, color=INK)
    return fig


# ------------------------------------------------------------------------------- Figure S1: cohort flow
def flow_figure(A: Aggregates):
    """Patients from the site registries to the primary analysis cohort, by site."""
    name = "FigureS1"
    rows = A.values["flow"]
    fig = plt.figure(figsize=(8.5, 5.0), facecolor="white")
    ax = fig.add_axes([.03, .03, .94, .94], xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")

    def total(k):
        return sum(r[k] for r in rows)

    def logged(where, k, value=None):
        value = total(k) if value is None else value
        LOG.add(name, where, f"{value:,}", f"flow: sum over sites of {k}", value)
        return f"{value:,}"

    def stage_box(y, title, fields, fill, accent=None, label=""):
        ax.add_patch(FancyBboxPatch((.015, y), .97, .21, boxstyle="round,pad=.006,rounding_size=.015",
                                    facecolor=fill, edgecolor="#b8c4cc" if accent else RULE, lw=1.0))
        if accent:
            ax.add_patch(Rectangle((.009, y - .005), .010, .220, facecolor=accent, edgecolor="none"))
        ax.text(.042, y + .158, title, weight="bold", size=12.4, va="center", color=INK)
        for k, r in enumerate(rows):
            xx = .155 + .230 * k
            if k > 0:
                ax.plot([xx - .115, xx - .115], [y + .016, y + .114], color=RULE, lw=.7)
            ax.text(xx, y + .093, SITE[r["site"]], va="center", ha="center", size=10.4, color=SUB)
            vals = "/".join(str(r[f]) for f in fields)
            LOG.add(name, f"{label} box, {SITE[r['site']]}", vals, f"flow[{r['site']}] " + " / ".join(fields), vals)
            ax.text(xx, y + .038, vals, va="center", ha="center", weight="bold", size=12, color=INK)

    def exclusion(y_top, y_bot, headline, detail):
        ymid = .5 * (y_top + y_bot)
        ax.annotate("", xy=(.22, y_bot + .008), xytext=(.22, y_top - .008),
                    arrowprops=dict(arrowstyle="-|>", color=SUB, lw=1.25))
        ax.annotate("", xy=(.315, ymid), xytext=(.22, ymid), arrowprops=dict(arrowstyle="-|>", color="#8a98a2", lw=.95))
        ax.add_patch(FancyBboxPatch((.322, ymid - .05), .663, .10, boxstyle="round,pad=.004,rounding_size=.012",
                                    facecolor="#fbfcfd", edgecolor="#cfd8de", lw=.85))
        ax.text(.342, ymid + .02, headline, va="center", size=10.6, color=INK, weight="bold")
        ax.text(.342, ymid - .022, detail, va="center", size=10.2, color=SUB)

    no_fu = []
    for r in rows:
        k = r["registry"] - r["followed"]
        LOG.add(name, f"first exclusion, {SITE[r['site']]}", str(k), f"flow[{r['site']}] registry - followed",
                f"{r['registry']} - {r['followed']}")
        no_fu.append(f"{SITE[r['site']]}: {k}")
    no_qtc = []
    for r in rows:
        LOG.add(name, f"second exclusion, {SITE[r['site']]}", str(r["qtc_missing"]),
                f"flow[{r['site']}] qtc_missing", r["qtc_missing"])
        if r["followed"] - r["primary"] != r["qtc_missing"]:
            raise ValueError("flow: the second exclusion must be the patients without QTc")
        no_qtc.append(f"{SITE[r['site']]}: {r['qtc_missing']}")
    n_var = A.values["fits"]["All sites"]["variants"]
    LOG.add(name, "primary box, variants", str(n_var), "fits.All sites.variants", n_var)
    excl1 = total("registry") - total("followed")
    LOG.add(name, "first exclusion, total", str(excl1), "flow: sum(registry) - sum(followed)",
            f"{total('registry')} - {total('followed')}")

    stage_box(.77, f"{logged('top box, total', 'registry')} eligible missense patients in the site registries",
              ["registry"], "#f5f7f9", label="top")
    exclusion(.764, .618, f"Excluded: {excl1} without eligible follow-up during documented treatment",
              "  ·  ".join(no_fu))
    stage_box(.402, f"{logged('middle box, total', 'followed')} followed during documented treatment  ·  "
                    f"{logged('middle box, events', 'events')} first events", ["events", "followed"], "#f5f7f9",
              label="middle")
    exclusion(.396, .250, f"Excluded: {logged('second exclusion, total', 'qtc_missing')} without the QTc required "
                          "for the primary model", "  ·  ".join(no_qtc))
    stage_box(.034, f"{logged('primary box, total', 'primary')} in the primary analysis  ·  "
                    f"{logged('primary box, events', 'primary_events')} first events  ·  {n_var} variants",
              ["primary_events", "primary"], "#fdf3f2", accent=RED, label="primary")
    return fig


# ------------------------------------------------------- Figure S3: peak tail current versus trafficking
def assays_figure(A: Aggregates):
    """Joint model of both assays (A) and the C-index gain of each beyond sex and QTc (B)."""
    name = "FigureS3"
    f, a = A.values["fits"], A.values["assays"]
    fig = plt.figure(figsize=(8.5, 4.9), facecolor="white")
    items = [("Peak tail current", "current", "current_joint", RED), ("Trafficking", "trafficking", "trafficking_joint", GOLD)]
    col_lab, col_val = .065, .735
    ax_l, ax_w = .30, .40

    def panel(y0, h, letter, header):
        ax = fig.add_axes([ax_l, y0, ax_w, h])
        ax.set_ylim(1.5, -.95)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        tr = blended(fig, ax)
        fig.text(.012, fig.transFigure.inverted().transform(ax.transData.transform((0, -.88)))[1], letter,
                 size=13, weight="bold", color=INK, va="center")
        ax.text(col_lab, -.88, "Assay", transform=tr, ha="left", va="center", size=10.6, color=SUB, weight="bold")
        ax.text(col_val, -.88, header, transform=tr, ha="left", va="center", size=10.6, color=SUB, weight="bold")
        for i, (label, *_rest) in enumerate(items):
            ax.text(col_lab, i, label, transform=tr, ha="left", va="center", size=11, color=INK, weight="bold")
        return ax, tr

    # Panel A: joint Cox model
    axA, trA = panel(.635, .30, "A", "HR (95% CI)")
    axA.set_xscale("log")
    axA.set_xlim(log_range((.74, 2.2), [f[m][k] for _, _, m, _ in items for k in ("lower", "upper")]))
    axA.set_xticks([.75, 1, 1.5, 2])
    axA.set_xticklabels(["0.75", "1", "1.5", "2"])
    axA.xaxis.set_minor_locator(ticker.NullLocator())
    axA.axvline(1.0, color=SUB, ls="--", lw=.95, zorder=1)
    axA.set_xlabel("Adjusted hazard ratio per 10 percentage points greater loss (log scale)", size=10.6, labelpad=5)
    for i, (label, key, model, color) in enumerate(items):
        r = f[model]
        axA.plot([r["lower"], r["upper"]], [i, i], color=color, lw=2.3, solid_capstyle="round", zorder=2)
        axA.scatter(r["hr"], i, s=70, color=color, edgecolors="white", lw=.9, zorder=3)
        axA.text(col_val, i, hr_ci(r), transform=trA, ha="left", va="center", size=11, color=INK,
                 weight="bold" if key == "current" else "normal")
        LOG.add(name, f"panel A, {label}", hr_ci(r), f"fits.{model}.hr, .lower, .upper",
                f"{r['hr']:.6f}, {r['lower']:.6f}, {r['upper']:.6f}")

    # Panel B: C-index gain beyond sex and QTc
    axB, trB = panel(.155, .30, "B", "Gain (95% CI)")
    axB.set_xlim(lin_range((-.035, .148), [x for _, key, _, _ in items for x in a[key]["gain_ci"]]))
    axB.set_xticks([0, .05, .10])
    axB.set_xticklabels(["0", "0.05", "0.10"])
    axB.axvline(0.0, color=SUB, ls="--", lw=.95, zorder=1)
    axB.set_xlabel("Gain in C-index beyond sex and QTc", size=10.6, labelpad=5)
    for i, (label, key, model, color) in enumerate(items):
        g = a[key]["gain"]
        lo, hi = a[key]["gain_ci"]
        axB.plot([lo, hi], [i, i], color=color, lw=2.3, solid_capstyle="round", zorder=2)
        axB.scatter(g, i, s=70, color=color, edgecolors="white", lw=.9, zorder=3)
        txt = f"{num3(g)} ({num3(lo)} to {num3(hi)})"
        axB.text(col_val, i, txt, transform=trB, ha="left", va="center", size=11, color=INK,
                 weight="bold" if key == "current" else "normal")
        LOG.add(name, f"panel B, {label}", txt, f"assays.{key}.gain, .gain_ci", f"{g:.6f}, {lo:.6f}, {hi:.6f}")
    return fig


# ------------------------------------------------------------------------- Figure S4: sensitivity analyses
S4_SECTIONS = [
    (None, [("Primary analysis", "All sites")]),
    ("Model specification", [
        ("Variant-cluster robust 95% CI", "primary_robust"),
        ("Adjusted for age at entry", "age"),
        ("Site-specific baseline hazard", "by_site"),
        ("Sex-specific baseline hazard", "by_sex"),
        ("Attained age, site-specific baselines", "attained_age"),
        ("Adjusted for pore region (residues {pore})", "pore"),
    ]),
    ("QTc", [
        ("Missing QTc imputed", "imputed"),
        ("Missing QTc imputed, site-specific baselines", "imputed_stratified"),
        ("USA: QTc during therapy ≤{window} before entry", "recent"),
    ]),
    ("Follow-up and eligibility", [
        ("Beta-blocker start clock with delayed entry,\nsite-specific baselines", "bb_clock_delayed"),
        ("Follow-up continued past treatment stop", "ignore_stops"),
        ("Mayo Clinic follow-up from first visit,\nany treatment*", "specialist"),
    ]),
    ("Prior events in the USA and Italy", [
        ("Without prior-event adjustment", "prior_base"),
        ("With prior-event adjustment", "prior_adj"),
    ]),
    ("Site omitted or combined", [
        ("France omitted", "omit_france"),
        ("Italy omitted", "omit_italy"),
        ("Japan omitted", "omit_japan"),
        ("USA omitted", "omit_usa"),
        ("France and Italy combined", "europe"),
    ]),
    ("ClinVar classification", [
        ("Adjusted for P/LP classification", "clinvar"),
        ("P/LP variants only", "plp"),
        ("All other classifications", "other"),
    ]),
]


def window_text(days):
    """The USA QTc window as printed (365 days = 1 year)."""
    return "1 year" if days == 365 else f"{days} days"


def sensitivity_figure(A: Aggregates):
    """Hazard ratio for peak tail current loss in each sensitivity analysis."""
    v = A.values
    f = v["fits"]
    pore = f"{v['definitions']['pore_residues'][0]}{EN}{v['definitions']['pore_residues'][1]}"
    window = window_text(v["definitions"]["recent_usa_qtc_max_lag_days"])
    rows, keymap = [], {}
    for title, items in S4_SECTIONS:
        if title:
            rows.append((title, None, None, False))
        for label, k in items:
            label = label.format(pore=pore, window=window)
            rows.append((label, f[k], INK if k == "All sites" else BLUE, k == "All sites"))
            keymap[label] = f"fits.{k}"
    fig = plt.figure(figsize=(8.5, 9.35), facecolor="white")
    forest(fig, "FigureS4", rows, (.545, .765, .085, .962), [1, 1.5, 2, 3], [.03, .515, .785],
           ["Analysis", "Events/patients", "HR (95% CI)"], (.80, 3.15), size=10, head_size=10,
           xlabel="Adjusted hazard ratio per 10 percentage points\ngreater peak tail current loss (log scale)",
           pooled_ref=f["All sites"]["hr"], zebra=True, source_of=lambda lab: keymap[lab])
    return fig


BUILDERS = {"Figure1": lambda A: km_figure(A, "Figure1"), "Figure2": multivariable_figure, "Figure3": sites_figure,
            "FigureS1": flow_figure, "FigureS2": lambda A: km_figure(A, "FigureS2"), "FigureS3": assays_figure,
            "FigureS4": sensitivity_figure, "FigureS5": lambda A: km_figure(A, "FigureS5")}


def save(fig, out: Path, name: str):
    """Save the PNG (300 dpi, RGB) and vector PDF of a figure; return its size and smallest printed font."""
    sizes = [t.get_fontsize() for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip()]
    png, pdf = out / "png" / f"{name}.png", out / "pdf" / f"{name}.pdf"
    kw = dict(bbox_inches="tight", pad_inches=.06, facecolor="white")
    fig.savefig(png, dpi=DPI, **kw)
    fig.savefig(pdf, **kw)
    plt.close(fig)
    im = Image.open(png)
    if im.mode != "RGB":
        im = im.convert("RGB")
    im.save(png, dpi=(DPI, DPI))
    w, h = im.width / DPI, im.height / DPI
    return dict(width_in=w, height_in=h, min_font_pt=min(sizes), min_printed_pt=min(sizes) * PRINT_WIDTH_IN / w)


def render(A: Aggregates, out: Path, only=None, font_dirs=(), figure2_style=None) -> dict:
    """Draw the figures into out/png and out/pdf; return the typography check of each (and the Figure 2 style)."""
    (out / "png").mkdir(parents=True, exist_ok=True)
    (out / "pdf").mkdir(parents=True, exist_ok=True)
    family = choose_font(font_dirs)
    apply_style(family)
    style = resolve_figure2_style(figure2_style)
    qa = {}
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*Glyph.*missing.*")
        for name in ORDER:
            if only and name not in only:
                continue
            fig = multivariable_figure(A, style) if name == "Figure2" else BUILDERS[name](A)
            qa[name] = save(fig, out, name)
            qa[name]["font"] = family
            qa[name]["font_files"] = dict(FONT_FILES)
            if name == "Figure2":
                qa[name]["style"] = style
    return qa


# --------------------------------------------------------------------------------------------- legends
def legends(A: Aggregates, figure2_style=None):
    """Title and legend text of every figure, written from the same values (numbers logged)."""
    v = A.values
    f = v["fits"]
    defs = v["definitions"]
    L = {}
    horizon = defs["km_display_horizon_years"]

    def n(fig, where, printed, source, value):
        return LOG.add(fig, f"legend: {where}", printed, source, value)

    def ep(fig, where, events, patients, source):
        return n(fig, where, f"{events}/{patients}", source, f"{events}/{patients}")

    abbrev_ci = "CI, confidence interval"
    abbrev_hr = "HR, hazard ratio"
    abbrev_qtc = "QTc, QT interval corrected for heart rate"
    abbrev_plp = "P/LP, pathogenic or likely pathogenic"
    pore = n("Figure2", "pore region residues", f"{defs['pore_residues'][0]}{EN}{defs['pore_residues'][1]}",
             "definitions.pore_residues", defs["pore_residues"])
    snapshot = n("Figure2", "ClinVar snapshot date", long_date(defs["clinvar_snapshot_date"]),
                 "definitions.clinvar_snapshot_date", defs["clinvar_snapshot_date"])

    def km_legend(name, primary):
        g = "tertile_primary" if primary else "tertile"
        km = v["kaplan_meier"][g]
        key = f"kaplan_meier.{g}"
        a, b = km["cutpoints_percent"][1:3]
        cuts = (n(name, "cut point 1", f"{a:.2f}%", f"{key}.cutpoints_percent[1]", a),
                n(name, "cut point 2", f"{b:.2f}%", f"{key}.cutpoints_percent[2]", b))
        n(name, "cut point 1 (range start)", f"{a:.2f}", f"{key}.cutpoints_percent[1]", a)
        thirds = []
        for grp in ASC:
            r = km["groups"][grp]
            if r["n"] != r["risk"]["0"]["at_risk"]:
                raise ValueError("third size and number at risk at time 0 differ")
            thirds.append(ep(name, f"{LABEL[grp].lower()} third events/patients", r["events"], r["n"],
                             f"{key}.groups.{grp}.events, .n"))
        risks = []
        for grp in ASC:
            s_h = km["groups"][grp]["risk"][str(horizon)]["survival"]
            risks.append(n(name, f"{horizon}-year risk, {LABEL[grp].lower()} third", f"{100 * (1 - s_h):.1f}%",
                           f"{key}.groups.{grp}.risk.{horizon}.survival (100 x (1 - survival))", s_h))
        tot = ep(name, "cohort events/patients", km["events"], km["n"], f"{key}.events, .n")
        lrp = n(name, "log-rank P", pfmt(km["logrank"]["p"]), f"{key}.logrank.p", km["logrank"]["p"])
        h = n(name, "horizon", str(horizon), "definitions.km_display_horizon_years", horizon)
        hd = n(name, "horizon (one decimal)", f"{horizon:.1f}", "definitions.km_display_horizon_years", horizon)
        return cuts, thirds, risks, tot, lrp, h, hd, exact_time_sentence(name, km, key)

    # Figure 1
    cuts, thirds, risks, tot, lrp, h, hd, exact1 = km_legend("Figure1", True)
    n_all = n("Figure1", "patients in Figure S2", str(v["kaplan_meier"]["tertile"]["n"]), "kaplan_meier.tertile.n",
              v["kaplan_meier"]["tertile"]["n"])
    L["Figure1"] = (
        "Cumulative probability of a first breakthrough event by thirds of peak tail current loss in the primary "
        "analysis cohort.",
        f"Kaplan–Meier estimates to {h} years in the primary analysis cohort ({tot} events/patients over full "
        f"follow-up), with shaded pointwise 95% CIs. Thirds of peak tail current loss were defined within this cohort: "
        f"≤{cuts[0]}, >{cuts[0][:-1]}–{cuts[1]} and >{cuts[1]} (events/patients {thirds[0]}, {thirds[1]} and "
        f"{thirds[2]} in the lower, middle and upper thirds; patients sharing a value fall in the same third). The cut "
        "points are not treatment thresholds. The percentage at the end of each curve is the Kaplan–Meier estimate "
        f"of the {h}-year risk, including events at or before {hd} years ({risks[0]}, {risks[1]} and {risks[2]}). "
        f"{exact1}Numbers at risk count patients with at least that many years of follow-up. "
        f"Log-rank {lrp} over {h} years. Loss is scaled from 0% (wild-type peak tail current) to 100% (no current). "
        "Follow-up starts at the start of documented beta-blocker therapy or, for Mayo Clinic (USA) patients treated "
        "before their first Mayo Clinic visit, at that visit. An event on the day therapy started was taken as the "
        "indication for treatment, not as an outcome. French records preferentially included patients with symptoms, "
        f"so the curves describe this study sample rather than population risk. Curves for all {n_all} patients "
        f"followed during treatment are in Figure S2. {abbrev_ci}."
    )

    # Figure 2
    wo, w, mv = v["models"]["multivariable_without"], v["models"]["multivariable_with"], v["multivariable"]
    mv_lr = v["tests"]["multivariable_lr"]
    mv_events = n("Figure2", "events", str(mv["events"]), "multivariable.events", mv["events"])
    mv_n = n("Figure2", "patients", str(mv["n"]), "multivariable.n", mv["n"])
    cw = n("Figure2", "C-index without", f"{wo['concordance']:.3f}", "models.multivariable_without.concordance",
           wo["concordance"])
    cf = n("Figure2", "C-index with", f"{w['concordance']:.3f}", "models.multivariable_with.concordance",
           w["concordance"])
    mv_chi2 = n("Figure2", "likelihood-ratio chi-square", f"{mv_lr['chi2']:.1f}", "tests.multivariable_lr.chi2",
                mv_lr["chi2"])
    mv_df = n("Figure2", "likelihood-ratio degrees of freedom", str(mv_lr["df"]), "tests.multivariable_lr.df",
              mv_lr["df"])
    mv_lrp = n("Figure2", "likelihood-ratio P", pfmt(mv_lr["p"]), "tests.multivariable_lr.p", mv_lr["p"])
    style2 = resolve_figure2_style(figure2_style)
    qtc_ms = figure2_qtc_ms(style2)
    mv_ci, mv_qtc, mv_marker, mv_scale = "95% CIs", "QTc (per 10 ms)", "", ""
    if style2 == "author_review":
        q = n("Figure2", "QTc increment drawn", str(qtc_ms), "renderer option FIGURE2_QTC_DISPLAY_MS", qtc_ms)
        alpha = n("Figure2", "asterisk rule", f"P < {MARKER_P}", "renderer option MARKER_P", MARKER_P)
        power = {2: "second", 3: "third", 4: "fourth", 5: "fifth", 6: "sixth"}[qtc_ms // QTC_RELEASE_MS]
        mv_ci, mv_qtc = "model-based 95% CIs", f"QTc (per {q} ms)"
        mv_marker = f"An asterisk denotes a 95% CI excluding 1 (Wald {alpha}). "
        mv_scale = f"The QTc estimates per {q} ms are those per 10 ms raised to the {power} power. "
    L["Figure2"] = (
        "Multivariable Cox models of a first breakthrough event, without and with peak tail current loss.",
        f"Mutually adjusted hazard ratios with {mv_ci} in the primary analysis cohort "
        f"({mv_events} events in {mv_n} patients"
        + ("" if not mv["primary_patients_without_clinvar_group"] else
           f"; {mv['primary_patients_without_clinvar_group']} without a ClinVar group are not included") + "). "
        "Open grey circles show the model without peak tail current; dark squares show the same model with peak tail "
        f"current loss added (red diamond, per 10 percentage points). {mv_marker}The predictors are age at entry "
        f"(per 10 years), male sex, {mv_qtc}, a variant in the pore region (residues {pore}) and a ClinVar "
        f"classification of pathogenic or likely pathogenic (P/LP) in the {snapshot} snapshot. {mv_scale}"
        "Age at entry is the age at the start "
        "of follow-up, which for Mayo Clinic patients treated before their first Mayo Clinic visit is the age at that "
        "visit. ClinVar classifications may rest in part on carriers from these same cohorts. Adding peak tail current "
        f"loss raised the apparent Harrell’s C-index from {cw} to {cf} (likelihood-ratio χ² {mv_chi2}, "
        f"{mv_df} degree{'' if mv_lr['df'] == 1 else 's'} of "
        f"freedom, {mv_lrp}). This comparison model has more terms than the primary model, which is adjusted for sex and "
        "QTc only, so its C-index gain is not the primary estimate. Cox models with Efron ties. "
        f"{abbrev_ci}; {abbrev_plp}; {abbrev_qtc}."
    )

    # Figure 3
    allr = f["All sites"]
    all_n = ep("Figure3", "all sites events/patients", allr["events"], allr["n"], "fits.All sites.events, .n")
    all_hr = n("Figure3", "all-sites HR (dotted line)", f"{allr['hr']:.2f}", "fits.All sites.hr", allr["hr"])
    pu = v["interaction"]["reported"]
    ps = v["interaction"]["sensitivity_site_stratified"]
    p_u = n("Figure3", "interaction P, site as covariate", pfmt(pu["p"]), "interaction.reported.p", pu["p"])
    df_u = n("Figure3", "interaction degrees of freedom", str(pu["df"]), "interaction.reported.df", pu["df"])
    p_s = n("Figure3", "interaction P, site-specific baselines", pfmt(ps["p"]),
            "interaction.sensitivity_site_stratified.p", ps["p"])
    lowest = v["legend_counts"]["lowest_site"]
    n("Figure3", "lowest site estimate", SITE[lowest], "legend_counts.lowest_site", lowest)
    L["Figure3"] = (
        "Hazard ratio for a first breakthrough event per 10 percentage points greater peak tail current loss, in all "
        "sites and by site.",
        f"Cox models adjusted for sex and QTc, fitted to all sites together (diamond; {all_n} events/patients) and to "
        "each site separately (squares), with 95% CIs. The dashed line marks HR 1 and the dotted line the all-sites "
        f"estimate (HR {all_hr}). The all-sites estimate is an average across sites whose estimates differ, with "
        f"{SITE[lowest]} the lowest; the sites also differ in patient selection and in how QTc was recorded. The "
        "interaction between peak tail current loss and site was tested by likelihood ratio with site as a covariate "
        f"({p_u}, {df_u} degrees of freedom; shown below the plot). In a sensitivity test with site-specific baseline "
        f"hazards, {p_s}. Leave-one-site-out estimates are in Figure S4. Sites: Bichat Hospital, Paris, France; "
        "Istituto Auxologico Italiano, Milan, Italy; National Cerebral and Cardiovascular Center, Suita, and Shiga "
        "University of Medical Science, Otsu, Japan; Mayo Clinic, Rochester, Minnesota, USA. "
        f"{abbrev_ci}; {abbrev_hr}; {abbrev_qtc}."
    )

    # Figure S1
    fl = {r["site"]: r for r in v["flow"]}
    jp = v["legend_counts"]["japan"]
    if (jp["registry"], jp["followed"]) != (fl["japan"]["registry"], fl["japan"]["followed"]):
        raise ValueError("Japanese counts differ between the legend and the flow")
    j_scope = n("FigureS1", "Japan registry carriers", str(jp["registry"]), "legend_counts.japan.registry", jp["registry"])
    j_doc = n("FigureS1", "Japan with documented beta-blocker treatment", str(jp["documented_start"]),
              "legend_counts.japan.documented_start", jp["documented_start"])
    j_fu = n("FigureS1", "Japan with follow-up during treatment", str(jp["followed"]), "legend_counts.japan.followed",
             jp["followed"])
    followed = sum(r["followed"] for r in v["flow"])
    if followed != v["kaplan_meier"]["tertile"]["n"]:
        raise ValueError("every followed patient must be in Figure S2")
    s1_fol = n("FigureS1", "patients followed (all with peak tail current)", str(followed),
               "flow: sum(followed) = kaplan_meier.tertile.n", followed)
    s1_q = n("FigureS1", "excluded without QTc", str(sum(r["qtc_missing"] for r in v["flow"])),
             "flow: sum(qtc_missing)", sum(r["qtc_missing"] for r in v["flow"]))
    L["FigureS1"] = (
        "Selection of patients from the site registries to the primary analysis cohort.",
        "Site registries comprise KCNH2 missense carriers at Bichat Hospital, Paris (France), Istituto Auxologico "
        "Italiano, Milan (Italy), National Cerebral and Cardiovascular Center, Suita, and Shiga University of Medical "
        "Science, Otsu (Japan) and Mayo Clinic, Rochester, Minnesota (USA). The top box shows patients at each site; "
        "the lower two boxes show events/patients; arrows show exclusions. Follow-up was eligible when it was recorded "
        "during documented beta-blocker therapy. France contributed its full registry for screening, but follow-up "
        "records were returned for a subset that preferentially included patients with symptoms. In Japan, "
        f"{j_doc} of {j_scope} registry carriers had documented beta-blocker treatment and {j_fu} had follow-up "
        f"during it. All {s1_fol} patients followed during treatment had a peak tail current measurement; the "
        f"{s1_q} excluded at the second step lacked the QTc required for the primary model (QTc recorded during "
        "therapy or, at Mayo Clinic, the latest ECG on or before entry). Variants are distinct missense variants. "
        f"{abbrev_qtc}."
    )

    # Figure S2
    cuts3, thirds3, risks3, tot3, lrp3s, h3, hd3, exact3 = km_legend("FigureS2", False)
    n_noqtc = n("FigureS2", "patients without QTc", str(f["imputed"]["missing"]), "fits.imputed.missing",
                f["imputed"]["missing"])
    L["FigureS2"] = (
        "Cumulative probability of a first breakthrough event by thirds of peak tail current loss in all patients "
        "followed during treatment.",
        f"As Figure 1, for all patients followed during documented beta-blocker therapy ({tot3} events/patients over "
        f"full follow-up), including the {n_noqtc} without the QTc required for the primary model; all had a peak tail "
        f"current measurement. Thirds were defined within this cohort: ≤{cuts3[0]}, >{cuts3[0][:-1]}–"
        f"{cuts3[1]} and >{cuts3[1]} (events/patients {thirds3[0]}, {thirds3[1]} and {thirds3[2]} in the lower, middle "
        f"and upper thirds). The percentage at the end of each curve is the Kaplan–Meier estimate of the {h3}-year "
        f"risk, including events at or before {hd3} years ({risks3[0]}, {risks3[1]} and {risks3[2]}). "
        f"{exact3}Numbers at risk count patients with at least that many years of follow-up. "
        f"Log-rank {lrp3s} over {h3} years. Shading shows pointwise 95% CIs. {abbrev_ci}; {abbrev_qtc}."
    )

    # Figure S3
    cj, a = f["current_joint"], v["assays"]
    s2_ep = ep("FigureS3", "both-assay set events/patients", cj["events"], cj["n"], "fits.current_joint.events, .n")
    if (f["trafficking_joint"]["n"], f["trafficking_joint"]["events"]) != (cj["n"], cj["events"]):
        raise ValueError("the joint assay model has one patient set")
    p_cur = n("FigureS3", "LR P, peak tail current added to trafficking", pfmt(a["current"]["lr_p"]),
              "assays.current.lr_p", a["current"]["lr_p"])
    p_tra = n("FigureS3", "LR P, trafficking added to peak tail current", pfmt(a["trafficking"]["lr_p"]),
              "assays.trafficking.lr_p", a["trafficking"]["lr_p"])
    d = a["difference"]
    dtxt = f"{num3(d['gain'])} (95% CI {num3(d['gain_ci'][0])} to {num3(d['gain_ci'][1])})"
    n("FigureS3", "paired difference in C-index gain", dtxt, "assays.difference.gain, .gain_ci",
      f"{d['gain']:.6f}, {d['gain_ci'][0]:.6f}, {d['gain_ci'][1]:.6f}")
    nboot = n("FigureS3", "bootstrap resamples", f"{d['attempted']:,}", "assays.difference.attempted (all successful)",
              f"{d['successful']}/{d['attempted']}")
    if d["successful"] != d["attempted"]:
        raise ValueError("the legend states that every bootstrap resample succeeded")
    L["FigureS3"] = (
        "Peak tail current and trafficking measured in the same patients.",
        f"Patients with both assays measured ({s2_ep} events/patients). (A) Joint Cox model including peak tail current "
        "loss, trafficking loss, sex and QTc; hazard ratios per 10 percentage points greater loss, with 95% CIs. "
        f"Incremental likelihood-ratio tests: peak tail current added to trafficking, {p_cur}; trafficking added to "
        f"peak tail current, {p_tra}. (B) Apparent gain in Harrell’s C-index when each assay was added separately "
        f"to sex and QTc, with 95% CIs from {nboot} bootstrap resamples of variant clusters (patients sharing a variant "
        "resampled together). The paired difference in gain between peak tail current and trafficking was "
        f"{dtxt}. Peak tail current was measured by automated patch clamp with wild-type and variant co-expression; "
        "the separate cell-surface trafficking assay used variant-only expression. Loss is scaled from 0% (wild type) "
        "to 100% (no function). Dashed lines mark HR 1 (A) and no gain (B). "
        f"{abbrev_ci}; {abbrev_hr}; {abbrev_qtc}."
    )

    # Figure S4
    hr4 = n("FigureS4", "primary HR (dotted line)", f"{allr['hr']:.2f}", "fits.All sites.hr", allr["hr"])
    ep4 = ep("FigureS4", "primary events/patients", allr["events"], allr["n"], "fits.All sites.events, .n")
    mi = v["legend_counts"]["imputation"]
    if (mi["imputed"], mi["patients"]) != (f["imputed"]["missing"], f["imputed"]["n"]):
        raise ValueError("imputation counts differ from the Figure S4 row")
    n_imp = n("FigureS4", "imputations", str(mi["imputations"]), "legend_counts.imputation.imputations", mi["imputations"])
    n_miss = n("FigureS4", "patients with imputed QTc", str(f["imputed"]["missing"]), "fits.imputed.missing",
               f["imputed"]["missing"])
    n_pre = n("FigureS4", "imputed using the pre-treatment QTc", str(mi["pre_treatment_qtc"]),
              "legend_counts.imputation.pre_treatment_qtc", mi["pre_treatment_qtc"])
    n_pre_j = n("FigureS4", "of which Japan", str(mi["pre_treatment_qtc_japan"]),
                "legend_counts.imputation.pre_treatment_qtc_japan", mi["pre_treatment_qtc_japan"])
    n_mayo = n("FigureS4", "USA imputed using the first later ECG", str(mi["usa_first_later_ecg"]),
               "legend_counts.imputation.usa_first_later_ecg", mi["usa_first_later_ecg"])
    n_rest = n("FigureS4", "imputed from the other covariates", str(mi["other_covariates_only"]),
               "legend_counts.imputation.other_covariates_only", mi["other_covariates_only"])
    extra = v["legend_counts"]["specialist_extra_france"]
    extra_txt = n("FigureS4", "further French patients (first-visit row)", count_word(extra),
                  "legend_counts.specialist_extra_france", extra)
    window = n("FigureS4", "USA QTc window", window_text(defs["recent_usa_qtc_max_lag_days"]),
               "definitions.recent_usa_qtc_max_lag_days", defs["recent_usa_qtc_max_lag_days"])
    LOG.add("FigureS4", "legend: pore region residues", pore, "definitions.pore_residues", defs["pore_residues"])
    LOG.add("FigureS4", "legend: ClinVar snapshot date", snapshot, "definitions.clinvar_snapshot_date",
            defs["clinvar_snapshot_date"])
    L["FigureS4"] = (
        "Sensitivity analyses of the association between peak tail current loss and a first breakthrough event.",
        "Each row shows the hazard ratio for peak tail current loss (per 10 percentage points), with its 95% CI, from "
        "the model named in the row; models are adjusted for sex and QTc unless the row states otherwise. The primary "
        f"analysis ({ep4} events/patients; diamond) is shown at the top. The dotted line marks its estimate (HR {hr4}) "
        "and the dashed line marks HR 1. Variant-cluster robust 95% CI: the primary model with standard errors that "
        "allow for correlation among patients who share a variant. Site- or sex-specific baseline hazard: the primary "
        "model stratified by site or by sex (sex is then not a covariate). Attained age: age as the time scale, with "
        "entry at the age at the start of follow-up and site-specific baseline hazards. Missing QTc imputed: the "
        f"{n_miss} patients without the QTc required for the primary model were added and their QTc was imputed "
        f"{n_imp} times, using the pre-treatment QTc where recorded ({n_pre} patients, {n_pre_j} from Japan) or, for "
        f"{n_mayo} USA patients, the first later ECG during follow-up; the remaining {n_rest} were imputed from the "
        "other covariates of the imputation model (site, sex, age, beta-blocker type, peak tail current loss, event "
        "status and cumulative hazard). Estimates were combined by Rubin’s rules. "
        f"In the USA QTc row, USA patients were kept only when their QTc was recorded during therapy and within {window} "
        "before entry. Beta-blocker start clock with delayed entry: time is measured "
        "from the start of beta-blocker therapy, and each patient enters the risk set at the start of follow-up, which "
        "for Mayo Clinic patients treated before their first Mayo Clinic visit is that visit; baseline hazards are "
        "site-specific. Follow-up continued past treatment stop: follow-up is not censored at a documented stop of "
        "therapy. *Mayo Clinic follow-up from first visit, any treatment: the earlier specialist-care definition, with "
        "follow-up at Mayo Clinic from the first visit to the last follow-up whether or not beta-blocker therapy was "
        f"documented; {extra_txt} further French patients, whose start of therapy was inferred, are "
        "included. Prior events: in the USA and Italy, the sites that recorded cardiac events before therapy, models "
        "with site-specific baseline hazards without and with adjustment for a cardiac event before therapy (USA: "
        "before or on the day the documented course started). ClinVar: P/LP denotes a pathogenic or likely pathogenic "
        f"classification in the {snapshot} ClinVar snapshot; {clinvar_other_sentence(v)}. "
        f"{abbrev_ci}; {abbrev_hr}; {abbrev_plp}; {abbrev_qtc}."
    )
    L["FigureS5"] = legend_s5(v)
    return L


def legend_s5(v):
    """Figure S5 (exploratory QTc subgroup): title and legend from the persisted values."""
    name = "FigureS5"
    q, km = v["qtc_subgroups"], v["kaplan_meier"]["qtc_subgroup"]
    key = "kaplan_meier.qtc_subgroup"
    horizon = v["definitions"]["km_display_horizon_years"]

    def n(where, printed, source, value):
        return LOG.add(name, f"legend: {where}", printed, source, value)

    def hrtxt(h):
        return f"{h['hr']:.2f} (95% CI {h['lower']:.2f}{EN}{h['upper']:.2f})"

    mx = n("QTc threshold", str(q["subgroup_max_ms"]), "qtc_subgroups.subgroup_max_ms", q["subgroup_max_ms"])
    lo_ms = n("sensitivity threshold", str(q["sensitivity_below_ms"]), "qtc_subgroups.sensitivity_below_ms",
              q["sensitivity_below_ms"])
    a, b = km["cutpoints_percent"][1:3]
    ep = n("subgroup events/patients", f"{km['events']}/{km['n']}", f"{key}.events, .n", f"{km['events']}/{km['n']}")
    th = {g: n(f"{LABEL[g].lower()} third events/patients", f"{km['groups'][g]['events']}/{km['groups'][g]['n']}",
               f"{key}.groups.{g}.events, .n", f"{km['groups'][g]['events']}/{km['groups'][g]['n']}") for g in ASC}
    rk = {g: n(f"{LABEL[g].lower()} third {horizon}-year risk",
               f"{100 * (1 - km['groups'][g]['risk'][str(horizon)]['survival']):.1f}%",
               f"{key}.groups.{g}.risk.{horizon}.survival (100 x (1 - survival))",
               km["groups"][g]["risk"][str(horizon)]["survival"]) for g in ASC}
    cut = [n(f"Figure 1 cut point {i}", f"{c:.2f}%", f"{key}.cutpoints_percent[{i}]", c) for i, c in ((1, a), (2, b))]
    n("Figure 1 cut point 1 (range start)", f"{a:.2f}", f"{key}.cutpoints_percent[1]", a)
    lr5 = n("log-rank P", pfmt(km["logrank"]["p"]), f"{key}.logrank.p", km["logrank"]["p"])
    hr5 = n("HR within subgroup", hrtxt(q["subgroup"]), "qtc_subgroups.subgroup.hr, .lower, .upper",
            f"{q['subgroup']['hr']:.6f}, {q['subgroup']['lower']:.6f}, {q['subgroup']['upper']:.6f}")
    sens = q["sensitivity"]
    ep4 = n("sensitivity events/patients", f"{sens['events']}/{sens['n']}", "qtc_subgroups.sensitivity.events, .n",
            f"{sens['events']}/{sens['n']}")
    hr4 = n("sensitivity HR", hrtxt(sens), "qtc_subgroups.sensitivity.hr, .lower, .upper",
            f"{sens['hr']:.6f}, {sens['lower']:.6f}, {sens['upper']:.6f}")
    lr4 = n("sensitivity log-rank P", pfmt(sens["logrank"]["p"]), "qtc_subgroups.sensitivity.logrank.p",
            sens["logrank"]["p"])
    cuts = q["sweep_ms"]
    le = [q["sweep"][f"le_{c}"]["hr"] for c in cuts]
    lt = [q["sweep"][f"lt_{c}"]["hr"] for c in cuts]
    first, last = n("sweep first threshold", str(cuts[0]), "qtc_subgroups.sweep_ms[0]", cuts[0]), \
        n("sweep last threshold", str(cuts[-1]), "qtc_subgroups.sweep_ms[-1]", cuts[-1])
    step = n("sweep step", str(cuts[1] - cuts[0]), "qtc_subgroups.sweep_ms (spacing)", cuts[1] - cuts[0])
    if any(b2 - a2 != cuts[1] - cuts[0] for a2, b2 in zip(cuts, cuts[1:])):
        raise ValueError("the legend describes evenly spaced thresholds")
    rng_le = n("HR range, QTc at or below threshold", f"{min(le):.2f} to {max(le):.2f}", "qtc_subgroups.sweep.le_*.hr",
               f"{min(le):.6f}, {max(le):.6f}")
    rng_lt = n("HR range, QTc below threshold", f"{min(lt):.2f} to {max(lt):.2f}", "qtc_subgroups.sweep.lt_*.hr",
               f"{min(lt):.6f}, {max(lt):.6f}")
    pc = n("continuous QTc interaction P", pfmt(q["interaction_continuous"]["p"]), "qtc_subgroups.interaction_continuous.p",
           q["interaction_continuous"]["p"])
    p5 = n("interaction P, split", pfmt(q["interaction_split"]["p"]), "qtc_subgroups.interaction_split.p",
           q["interaction_split"]["p"])
    h = n("horizon", str(horizon), "definitions.km_display_horizon_years", horizon)
    hd = n("horizon (one decimal)", f"{horizon:.1f}", "definitions.km_display_horizon_years", horizon)
    lim = v["tables"]["table2"]["qtc_limits_ms"]
    lims = n("QTc limits", f"{lim[0]}{EN}{lim[1]}", "tables.table2.qtc_limits_ms", lim)
    title = ("Cumulative probability of a first breakthrough event by thirds of peak tail current loss in patients "
             f"with QTc of {mx} ms or less.")
    body = (
        f"Kaplan\u2013Meier estimates to {h} years, with "
        f"shaded pointwise 95% CIs, in the patients of the primary analysis cohort whose QTc was {mx} ms or less ({ep} "
        f"events/patients). QTc is the value used in the primary model before values were limited to {lims} ms: "
        f"recorded during beta-blocker therapy or, at Mayo Clinic, the latest ECG on or before entry. {mx} ms is the "
        "conventional threshold for marked QTc prolongation during beta-blocker therapy. Thirds use the Figure 1 cut "
        f"points (\u2264{cut[0]}, >{cut[0][:-1]}\u2013{cut[1]} and >{cut[1]}). Events/patients were {th['Low']}, "
        f"{th['Middle']} and {th['High']} in the lower, middle and upper thirds, and the {h}-year risks, including "
        f"events at or before {hd} years, were {rk['Low']}, {rk['Middle']} and {rk['High']}. Log-rank {lr5} over "
        f"{h} years. Within this subgroup, the hazard ratio per 10 percentage points greater peak tail current loss, "
        f"adjusted for sex and QTc, was {hr5}. With QTc below {lo_ms} ms instead, events/patients were {ep4}, the hazard "
        f"ratio was {hr4} and log-rank {lr4}. Across thresholds from {first} to {last} ms in {step}-ms steps, the hazard "
        f"ratio ranged from {rng_le} for subgroups defined as QTc at or below the threshold ({rng_lt} for QTc below the "
        "threshold). With QTc kept continuous, in the full primary cohort, the likelihood-ratio test for interaction "
        "between peak tail current loss "
        f"and QTc gave {pc}; for the split at {mx} ms, {p5}. Both interaction tests were in the full primary cohort. The association was also present in patients with QTc of "
        f"{mx} ms or less, and there was no evidence that it differed by QTc. CI, confidence interval; QTc, QT interval "
        "corrected for heart rate."
    )
    return title, body


CLINVAR_PHRASE = {"Conflicting classifications of pathogenicity": "conflicting",
                  "Uncertain significance": "uncertain significance", "not provided": "not provided",
                  "Not found": "not in ClinVar"}


def clinvar_other_sentence(v) -> str:
    """'all other classifications comprise ...' from the labels of the non-P/LP group (and the benign check)."""
    labels = list(v["legend_counts"]["clinvar_other_labels"])
    LOG.add("FigureS4", "legend: composition of 'all other classifications'", "; ".join(labels),
            "legend_counts.clinvar_other_labels; tables.table_s2.benign_or_likely_benign_present",
            "; ".join(labels))
    known = [CLINVAR_PHRASE[k] for k in CLINVAR_PHRASE if k in labels]
    known += [k.lower() for k in labels if k not in CLINVAR_PHRASE]
    listing = ", ".join(known[:-1]) + (" and " if len(known) > 1 else "") + known[-1] if known else "none"
    text = f"all other classifications comprise {listing}"
    if not v["tables"]["table_s2"]["benign_or_likely_benign_present"]:
        text += "; no variant in the cohort was classified benign or likely benign"
    return text


def exact_time_sentence(name, km, key) -> str:
    """Events at exactly a printed time (counted in the risk at that time), by third; empty when there are none."""
    items = []
    for year in sorted({int(y) for g in ASC for y in km["groups"][g]["events_exactly_at"]}):
        for grp in ASC:
            c = km["groups"][grp]["events_exactly_at"][str(year)]
            if c:
                items.append((c, year, LABEL[grp].lower()))
    if not items:
        return ""
    parts = []
    for i, (c, year, third) in enumerate(items):
        word = count_word(c)
        if i == 0:
            parts.append(f"{word.capitalize()} event{'s' if c > 1 else ''} {'fall' if c > 1 else 'falls'} exactly at "
                         f"{year} years ({third} third)")
        else:
            parts.append(f"{word} exactly at {year} years ({third} third)")
    total = sum(c for c, _, _ in items)
    text = (", ".join(parts[:-1]) + " and " + parts[-1] if len(parts) > 1 else parts[0])
    text += "; each is counted in the risk at that time. " if total > 1 else "; it is counted in the risk at that time. "
    LOG.add(name, "legend: events exactly at a printed time", text.strip(), f"{key}.groups.*.events_exactly_at",
            "; ".join(f"{c} at {y} y ({t})" for c, y, t in items))
    return text
