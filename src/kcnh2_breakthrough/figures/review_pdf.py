"""The review PDF of the display items: tables and figures in article order, each followed by its legend or notes.

Reads, from the display output folder: tables.json and legends.json (written by figures/displays.py from the
aggregate release) and png/<Figure>.png. Each display item starts on a new page. Figures sit at full text width with
the legend beneath; tables are text tables in journal style (title above, three horizontal rules, 9-pt body, numbers
right-aligned, notes beneath; landscape when too wide for portrait). US Letter, 1-inch margins, Liberation Sans from
the repository's fonts/ folder (embedded), the files the figures use; Arial, Liberation Sans or Arimo installed on the
machine only when that folder is absent. Also writes legends.md in the same order.
"""
from __future__ import annotations

import json
from pathlib import Path
from xml.sax.saxutils import escape

from PIL import Image as PILImage
from reportlab.lib.enums import TA_RIGHT
from reportlab.lib.pagesizes import landscape, letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (BaseDocTemplate, Frame, Image, KeepTogether, NextPageTemplate, PageBreak,
                                PageTemplate, Paragraph, Spacer, Table, TableStyle)

PDF_NAME = "KCNH2_display_items.pdf"
MARGIN = 1.0 * inch
BODY_PT, NOTE_PT, LEGEND_PT = 9, 9, 11
PAD = 4
FAMILIES = (("Arial", "arial"), ("Liberation Sans", "liberation"), ("Arimo", "arimo"))
# The repository's font files (display_figures.BUNDLED_FONTS): style -> file name.
BUNDLED = {"regular": "LiberationSans-Regular.ttf", "bold": "LiberationSans-Bold.ttf",
           "italic": "LiberationSans-Italic.ttf", "bolditalic": "LiberationSans-BoldItalic.ttf"}


def _register(name, paths):
    """Register four TrueType files (regular, bold, italic, bold italic) as one reportlab family; return its name."""
    for key, p in paths.items():
        pdfmetrics.registerFont(TTFont(f"{name}-{key}", str(p)))
    pdfmetrics.registerFontFamily(name, normal=f"{name}-regular", bold=f"{name}-bold",
                                  italic=f"{name}-italic", boldItalic=f"{name}-bolditalic")
    return name


def register_fonts(font_dirs=()):
    """Register the repository's Liberation Sans files (fonts/), so that the PDF never depends on an installed font;
    when that folder is incomplete, Arial if installed (TrueType), else Liberation Sans or Arimo. Return the reportlab
    family name."""
    from matplotlib import font_manager
    from kcnh2_breakthrough.figures.display_figures import BUNDLED_FONTS
    bundled = {key: BUNDLED_FONTS / name for key, name in BUNDLED.items()}
    if all(p.is_file() for p in bundled.values()):
        return _register("LiberationSans", bundled)
    for folder in font_dirs:
        if folder and Path(folder).is_dir():
            for ttf in sorted(Path(folder).glob("*.ttf")):
                font_manager.fontManager.addfont(str(ttf))
    styles = {"regular": ("normal", "normal"), "bold": ("bold", "normal"),
              "italic": ("normal", "italic"), "bolditalic": ("bold", "italic")}
    for family, stem in FAMILIES:
        paths = {}
        for key, (weight, style) in styles.items():
            try:
                p = font_manager.findfont(font_manager.FontProperties(family=family, weight=weight, style=style),
                                          fallback_to_default=False)
            except ValueError:
                break
            if stem not in Path(p).stem.lower() or not p.lower().endswith(".ttf"):
                break
            paths[key] = p
        if len(paths) == len(styles):
            return _register(family.replace(" ", ""), paths)
    raise SystemExit("Neither Arial nor Liberation Sans nor Arimo TrueType files were found (use --fonts).")


class Doc(BaseDocTemplate):
    """US Letter document with portrait and landscape pages, a header line on page 1 and page numbers."""

    def __init__(self, path, family, first, header, **kw):
        super().__init__(str(path), pagesize=letter, leftMargin=MARGIN, rightMargin=MARGIN, topMargin=MARGIN,
                         bottomMargin=MARGIN, initialFontName=f"{family}-regular", **kw)
        self.family = family
        self.header = header
        self.starts = {}
        templates = {}
        for name, size in (("portrait", letter), ("landscape", landscape(letter))):
            w, h = size
            frame = Frame(MARGIN, MARGIN, w - 2 * MARGIN, h - 2 * MARGIN, leftPadding=0, rightPadding=0,
                          topPadding=0, bottomPadding=0, id=f"body-{name}")
            templates[name] = PageTemplate(id=name, frames=[frame], onPage=self.decorate, pagesize=size)
        other = "landscape" if first == "portrait" else "portrait"
        self.addPageTemplates([templates[first], templates[other]])

    def decorate(self, canvas, doc):
        """Header (page 1) and page number."""
        w, h = canvas._pagesize
        canvas.saveState()
        canvas.setFont(f"{self.family}-regular", 8.5)
        canvas.setFillGray(.35)
        if doc.page == 1:
            canvas.drawString(MARGIN, h - MARGIN + 18, self.header)
        canvas.drawCentredString(w / 2, MARGIN - 30, str(doc.page))
        canvas.restoreState()

    def afterFlowable(self, flowable):
        """Record the page on which each display item starts."""
        item = getattr(flowable, "item_id", None)
        if item and item not in self.starts:
            self.starts[item] = (self.page, "landscape" if self.pageTemplate.id == "landscape" else "portrait")


def styles(family):
    """Paragraph styles of legends, titles, table cells and notes."""
    reg, bold = f"{family}-regular", f"{family}-bold"
    s = dict(
        legend=ParagraphStyle("legend", fontName=reg, fontSize=LEGEND_PT, leading=14.6),
        title=ParagraphStyle("title", fontName=reg, fontSize=LEGEND_PT, leading=14.6, spaceAfter=6),
        cell=ParagraphStyle("cell", fontName=reg, fontSize=BODY_PT, leading=11.2),
        num=ParagraphStyle("num", fontName=reg, fontSize=BODY_PT, leading=11.2, alignment=TA_RIGHT),
        head=ParagraphStyle("head", fontName=bold, fontSize=BODY_PT, leading=11.2),
        headnum=ParagraphStyle("headnum", fontName=bold, fontSize=BODY_PT, leading=11.2, alignment=TA_RIGHT),
        note=ParagraphStyle("note", fontName=reg, fontSize=NOTE_PT, leading=11.5, spaceBefore=2.5),
    )
    s["indent"] = ParagraphStyle("indent", parent=s["cell"], leftIndent=9)
    return s, reg, bold


def table_layout(t, reg, bold, portrait_w, landscape_w):
    """Column widths from the text itself; landscape only when the table cannot fit a portrait page.
    Numeric columns never wrap their values; spare width first lets wrapped column heads run on fewer lines
    (up to 1.6 in per column), then widens the label column when the table is wide."""
    rows = t["rows"]
    ncol = len(t["header"])
    emph = set(t.get("emphasis", []))
    strong = [r.get("kind") == "subtotal" or i in emph for i, r in enumerate(rows)]
    slack = 2 * PAD + 3
    num, full = [], []
    for j in range(1, ncol):
        cells = [r["cells"][j - 1] for r in rows]
        w_body = max(stringWidth(c, bold if b else reg, BODY_PT) for c, b in zip(cells, strong))
        w_word = max(stringWidth(word, bold, BODY_PT) for word in t["header"][j].split())
        num.append(max(w_body, w_word) + slack)
        full.append(min(stringWidth(t["header"][j], bold, BODY_PT) + slack, 1.6 * inch))
    lab_body = max(stringWidth(r["label"], bold if (r.get("kind") in ("section", "subtotal") or b) else reg, BODY_PT)
                   + (9 if r.get("indent") else 0) for r, b in zip(rows, strong))
    lab = max(lab_body, stringWidth(t["header"][0], bold, BODY_PT)) + PAD + 2
    natural = lab + sum(num)
    orient, avail = ("portrait", portrait_w) if natural <= portrait_w else ("landscape", landscape_w)
    if natural > avail:                                      # wrap the label column rather than overflow
        lab = max(avail - sum(num), 1.6 * inch)
        return orient, [lab] + num
    spare = avail - natural
    for j in sorted(range(len(num)), key=lambda j: num[j] - full[j]):
        grow = max(0.0, full[j] - num[j])
        take = min(grow, spare)
        num[j] += take
        spare -= take
    if lab + sum(num) >= .72 * avail:                        # wide tables span the text width
        lab = avail - sum(num)
    return orient, [lab] + num


def table_flowables(t, st, reg, bold, widths):
    """Title, table and notes of one table."""
    ncol = len(t["header"])
    head = [Paragraph(escape(t["header"][0]), st["head"])] + [Paragraph(escape(h), st["headnum"])
                                                              for h in t["header"][1:]]
    data, cmds = [head], []
    emph = set(t.get("emphasis", []))
    for i, r in enumerate(t["rows"], start=1):
        kind = r.get("kind", "row")
        strong = kind in ("section", "subtotal") or (i - 1) in emph
        lab = escape(r["label"])
        lab = f"<b>{lab}</b>" if strong else lab
        row = [Paragraph(lab, st["indent"] if r.get("indent") else st["cell"])]
        for c in r["cells"]:
            c = escape(c)
            row.append(Paragraph(f"<b>{c}</b>" if (strong and kind != "section") else c, st["num"]))
        data.append(row)
    tbl = Table(data, colWidths=widths, repeatRows=1, hAlign="LEFT")
    cmds += [
        ("FONTNAME", (0, 0), (-1, -1), reg), ("FONTSIZE", (0, 0), (-1, -1), BODY_PT),
        ("LINEABOVE", (0, 0), (-1, 0), 0.9, "black"),
        ("LINEBELOW", (0, 0), (-1, 0), 0.6, "black"),
        ("LINEBELOW", (0, -1), (-1, -1), 0.9, "black"),
        ("VALIGN", (0, 0), (-1, 0), "BOTTOM"),
        ("VALIGN", (0, 1), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), PAD), ("RIGHTPADDING", (0, 0), (-1, -1), PAD),
        ("LEFTPADDING", (0, 0), (0, -1), 0), ("RIGHTPADDING", (-1, 0), (-1, -1), 0),
        ("TOPPADDING", (0, 0), (-1, -1), 2.6), ("BOTTOMPADDING", (0, 0), (-1, -1), 2.6),
        ("TOPPADDING", (0, 0), (-1, 0), 4), ("BOTTOMPADDING", (0, 0), (-1, 0), 4),
    ]
    tbl.setStyle(TableStyle(cmds))
    title = Paragraph(f"<b>{escape(t['id'])}. {escape(t['title'])}</b>", st["title"])
    title.item_id = t["id"]
    notes = [Paragraph(escape(n), st["note"]) for n in t["notes"]]
    block = KeepTogether([title, tbl])
    block.item_id = t["id"]
    return [block] + [Spacer(1, 4)] + notes


def figure_flowables(fid, item, out, st, text_w, text_h):
    """Figure at full text width and its legend."""
    png = out / item["file"]
    with PILImage.open(png) as im:
        w_px, h_px = im.size
    height = text_w * h_px / w_px
    if height > text_h - 24:
        raise SystemExit(f"{fid} is taller than the text frame at full width")
    img = Image(str(png), width=text_w, height=height)
    img.item_id = fid
    leg = Paragraph(f"<b>{escape(fid)}. {escape(item['title'])}</b> {escape(item['legend'])}", st["legend"])
    return [img, Spacer(1, 14), leg], (w_px, round(w_px / (text_w / inch)), round(height / inch, 2))


def build(out: Path, order: list, release: str, font_dirs=()) -> Path:
    """Write the review PDF and legends.md into `out` (tables.json, legends.json and png/ must be there)."""
    family = register_fonts(font_dirs)
    st, reg, bold = styles(family)
    legends = json.loads((out / "legends.json").read_text())
    tables = {t["id"]: t for t in json.loads((out / "tables.json").read_text())["tables"]}
    if set(order) != set(legends) | set(tables):
        raise ValueError(f"display order and display items differ: {set(order) ^ (set(legends) | set(tables))}")
    pw, ph = letter[0] - 2 * MARGIN, letter[1] - 2 * MARGIN
    lw = landscape(letter)[0] - 2 * MARGIN
    plan = []
    for item in order:
        if item in tables:
            orient, widths = table_layout(tables[item], reg, bold, pw, lw)
            plan.append((item, orient, widths))
        else:
            plan.append((item, "portrait", None))
    header = f"KCNH2 breakthrough events -- tables, figures and legends (release {release})"
    doc = Doc(out / PDF_NAME, family, plan[0][1], header,
              title=f"KCNH2 breakthrough events: tables, figures and legends (release {release})",
              subject="Display items of the article", author="", creator="kcnh2_breakthrough.figures.review_pdf")
    story = []
    for k, (item, orient, widths) in enumerate(plan):
        if k > 0:
            story += [NextPageTemplate(orient), PageBreak()]
        if widths is not None:
            story += table_flowables(tables[item], st, reg, bold, widths)
        else:
            flow, _ = figure_flowables(item, legends[item], out, st, pw, ph)
            story += flow
    doc.build(story)
    md = [f"# KCNH2 breakthrough events -- table titles and notes, figure legends (release {release})", "",
          "In article order.", ""]
    for item in order:
        if item in tables:
            t = tables[item]
            md.append(f"**{t['id']}. {t['title']}**")
            md.append("")
            md += [f"{n}  " for n in t["notes"]]
            md.append("")
        else:
            md.append(f"**{item}. {legends[item]['title']}** {legends[item]['legend']}")
            md.append("")
    (out / "legends.md").write_text("\n".join(md))
    return out / PDF_NAME
