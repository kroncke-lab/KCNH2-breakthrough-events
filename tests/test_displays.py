"""Display items are rendered from the public aggregate release alone (aggregates/), every printed number comes
from it, and a value missing from it stops the rendering."""
from __future__ import annotations

import json
import re
import shutil
from pathlib import Path

import pytest

from kcnh2_breakthrough.figures import display_figures, displays
from kcnh2_breakthrough.figures.aggregates import Aggregates, MissingDisplayValue, sha256
from kcnh2_breakthrough.figures.numbers import LOG

REPO = Path(__file__).resolve().parents[1]
RELEASE = REPO / "aggregates"
NUMBER = re.compile(r"(?<![A-Za-z\d])\d+(?:[.,]\d+)*")   # not inside names such as KCNH2
CROSS_REFERENCE = re.compile(r"\b(?:Figures?|Tables?) S?\d+(?:–S?\d+)?")
# Numbers that are definitions, not results: 95% CIs, HR 1, per 10 units, 0-100% scale, 1 degree of freedom.
DEFINITIONAL = {"0", "1", "10", "100", "95"}


@pytest.fixture(scope="module")
def rendered(tmp_path_factory):
    out = tmp_path_factory.mktemp("displays")
    displays.render(RELEASE, out, "figures")
    return out, list(LOG.rows)


def texts(out: Path) -> dict:
    """Every legend and every table (title, header, cells and notes) as text, by display item."""
    leg = json.loads((out / "legends.json").read_text())
    tabs = json.loads((out / "tables.json").read_text())["tables"]
    found = {k: v["title"] + " " + v["legend"] for k, v in leg.items()}
    for t in tabs:
        cells = [c for r in t["rows"] for c in [r["label"]] + r["cells"]]
        found[t["id"]] = " ".join([t["title"], *t["notes"], *t["header"], *cells])
    return found


def test_all_display_items_render_from_the_release_alone(rendered):
    out, _ = rendered
    order = displays.DISPLAY_ORDER
    figures = {k.replace(" ", "") for k in order if k.startswith("Figure")}
    assert {p.stem for p in (out / "png").glob("*.png")} == figures
    assert {p.stem for p in (out / "pdf").glob("*.pdf")} == figures
    assert {t["id"] for t in json.loads((out / "tables.json").read_text())["tables"]} == {
        k for k in order if k.startswith("Table")}
    assert set(json.loads((out / "legends.json").read_text())) == {k for k in order if k.startswith("Figure")}


def test_every_printed_number_is_logged_with_a_key_of_the_release(rendered):
    out, rows = rendered
    for item, text in texts(out).items():
        logged = {tok for r in rows if r[0] == item for tok in NUMBER.findall(r[2])}
        printed = set(NUMBER.findall(CROSS_REFERENCE.sub(" ", text)))
        assert printed - logged - DEFINITIONAL == set(), item
    values = json.loads((RELEASE / "display_values.json").read_text())
    for _, _, _, source, _ in rows:
        if source.startswith("renderer option "):    # display choices of the renderer, such as QTc per 50 ms
            assert source.split()[2] in display_figures.RENDERER_OPTIONS, source
            continue
        top = source.split(".")[0].split(":")[0].split("[")[0].strip()
        assert top in values or top in ("flow", "fits"), source


def test_a_missing_value_stops_the_rendering(tmp_path):
    folder = tmp_path / "release"
    shutil.copytree(RELEASE, folder)
    values = json.loads((folder / "display_values.json").read_text())
    del values["fits"]["All sites"]["hr"]
    (folder / "display_values.json").write_text(json.dumps(values))
    manifest = json.loads((folder / "MANIFEST.json").read_text())
    manifest["files"]["display_values.json"]["sha256"] = sha256(folder / "display_values.json")
    (folder / "MANIFEST.json").write_text(json.dumps(manifest))
    with pytest.raises(MissingDisplayValue, match="fits.All sites.hr"):
        displays.render(folder, tmp_path / "out", "figures")


def test_a_changed_file_is_refused(tmp_path):
    folder = tmp_path / "release"
    shutil.copytree(RELEASE, folder)
    with open(folder / "km_curves_grid.csv", "a") as fh:
        fh.write("\n")
    with pytest.raises(ValueError, match="SHA-256"):
        Aggregates(folder)


def test_kaplan_meier_release_is_on_the_fixed_grid():
    a = Aggregates(RELEASE)
    per_year = a.values["kaplan_meier"]["tertile"]["grid_per_year"]
    steps = (a.grid.year * per_year).round(9)
    assert (steps == steps.round()).all()
    assert a.grid.year.max() == a.values["definitions"]["km_display_horizon_years"]


def test_descriptives_are_stored_at_the_printed_precision():
    from kcnh2_breakthrough.figures import display_tables
    from kcnh2_breakthrough.models import display_values as dv

    assert {c: nd for _, c, nd in display_tables.CONTINUOUS} == {c: nd for c, _, nd in dv.CONTINUOUS}
    assert dv.quartiles([1.0, 2.0, 3.0, 8.799452429842573], 1) == [1.8, 2.5, 4.4]
    assert dv.quartiles([470.5, 437.5], 0) == [446.0, 454.0, 462.0] and dv.quartiles([5.0], 1) is None
    values = json.loads((RELEASE / "display_values.json").read_text())
    stored = [(q, nd) for c in values["tables"]["table1"]["columns"].values() for col, _, nd in dv.CONTINUOUS
              for q in c["quartiles"][col] or []]
    stored += [(q, nd) for col, _, nd in dv.CONTINUOUS for k in ("event", "no_event", "not_included")
               for q in values["tables"]["table_s1"]["continuous"][col][k] or []]
    assert stored and all(dv.half_up(q, nd) == q for q, nd in stored)


def test_article_text_values_are_released_and_logged(rendered):
    _, rows = rendered
    ph = json.loads((RELEASE / "display_values.json").read_text())["text_values"]["proportional_hazards_primary"]
    assert {k for k in ph if k.endswith("_p")} == {"sex_numeric_p", "qtc_per_10ms_p", "peak_tail_p"}
    logged = [r for r in rows if r[0] == displays.TEXT_ITEM]
    assert [r[3] for r in logged] == [f"text_values.proportional_hazards_primary.{t}_p" for t, _ in displays.TEXT_VALUES]
