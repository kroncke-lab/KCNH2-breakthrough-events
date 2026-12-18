"""The public aggregate release: the only input of the display renderers.

The release is a folder with four files and MANIFEST.json (SHA-256 and a one-line description of each):
  display_values.json   every number printed in a table, figure, legend or table note (step 11b);
  km_curves_grid.csv    the Kaplan-Meier curves of Figures 1, S2 and S5 on a fixed time grid;
  model_terms.csv       every term of every displayed Cox model (lifelines);
  r_verification.csv    the same models refitted in R survival, term by term.
`export()` writes the folder from a run's figure_data/; `Aggregates` reads it, checks the hashes and gives the
renderers values through `Strict` dictionaries, so a value missing from the file stops the rendering with its key.
"""
from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

import pandas as pd

FILES = {
    "display_values.json": "every number printed in Tables 1, 2, S1-S3, Figures 1-3, S1-S5 and their legends and "
                           "notes, with every term of every displayed Cox model and the cohort counts",
    "km_curves_grid.csv": "Kaplan-Meier curves (survival and pointwise 95% limits) of Figures 1, S2 and S5 by third of "
                          "peak tail current loss, on a fixed time grid from 0 to 15 years",
    "model_terms.csv": "every term of every displayed Cox model as fitted in Python (lifelines, Efron ties)",
    "r_verification.csv": "every displayed Cox model refitted in R (survival, Efron ties): Python and R estimates "
                          "and their differences, term by term",
}
MANIFEST = "MANIFEST.json"
FORMAT = "kcnh2-aggregate-release/1"


class MissingDisplayValue(KeyError):
    """A display item needs a value that the aggregate release does not hold."""


class Strict(dict):
    """Dictionary of the release that names the full key path of a missing value."""

    def __init__(self, data: dict, path: str = ""):
        super().__init__({k: wrap(v, f"{path}.{k}" if path else str(k)) for k, v in data.items()})
        self.path = path

    def __missing__(self, key):
        where = f"{self.path}.{key}" if self.path else str(key)
        raise MissingDisplayValue(f"'{where}' is not in display_values.json; rerun step 11b (models stage)")


def wrap(value, path: str):
    """Strict dictionaries all the way down (lists keep their elements, wrapped)."""
    if isinstance(value, dict):
        return Strict(value, path)
    if isinstance(value, list):
        return [wrap(v, f"{path}[{i}]") for i, v in enumerate(value)]
    return value


def sha256(path: Path) -> str:
    """SHA-256 of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


class Aggregates:
    """The aggregate release in `folder`, checked against its manifest."""

    def __init__(self, folder: Path):
        self.folder = Path(folder)
        manifest_path = self.folder / MANIFEST
        if not manifest_path.is_file():
            raise FileNotFoundError(f"{manifest_path} is missing: not an aggregate release folder")
        self.manifest = json.loads(manifest_path.read_text())
        for name in FILES:
            entry = self.manifest["files"].get(name)
            if entry is None or not (self.folder / name).is_file():
                raise FileNotFoundError(f"{name} is missing from the aggregate release {self.folder}")
            if sha256(self.folder / name) != entry["sha256"]:
                raise ValueError(f"{name} does not match the SHA-256 in {MANIFEST}")
        raw = json.loads((self.folder / "display_values.json").read_text())
        self.values = Strict(raw)
        self.release = raw["release"]
        self.grid = pd.read_csv(self.folder / "km_curves_grid.csv", float_precision="round_trip")


def export(figure_data: Path, dest: Path) -> Path:
    """Write the aggregate release from a run's figure_data/ folder (step 12): the four files and MANIFEST.json."""
    run_manifest = json.loads((figure_data / "manifest.json").read_text())
    dest.mkdir(parents=True, exist_ok=True)
    files = {}
    for name, description in FILES.items():
        shutil.copyfile(figure_data / name, dest / name)
        digest = sha256(dest / name)
        if digest != run_manifest["files"][name]["sha256"]:
            raise ValueError(f"{name} changed after step 11b wrote it")
        files[name] = dict(sha256=digest, bytes=(dest / name).stat().st_size, description=description)
    values = json.loads((figure_data / "display_values.json").read_text())
    km = values["kaplan_meier"]["tertile"]
    grid_step = 1 / km["grid_per_year"]
    (dest / MANIFEST).write_text(json.dumps(dict(
        format=FORMAT, release=values["release"], synthetic=values["synthetic"], files=files,
        kaplan_meier_grid=(f"Each curve is the Kaplan-Meier step function evaluated at t = k/{km['grid_per_year']} years "
                           f"(k = 0, 1, ...; step {grid_step:.2f} years, about {grid_step * 365.25:.0f} days) from 0 to "
                           f"{values['definitions']['km_display_horizon_years']} years: the value at each grid point "
                           "includes every event at or before it. Event and censoring days cannot be read from it."),
        content=("Aggregate values only: no patient-level row, identifier or date. Counts below five appear only "
                 "where the article prints them."),
        software=run_manifest["software"],
    ), indent=1) + "\n")
    return dest
