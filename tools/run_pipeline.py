#!/usr/bin/env python3
"""Run the analysis pipeline step by step.

Study data (the study team; needs the private registry and input configuration):
    python tools/run_pipeline.py run                     # every step in order; run again to continue after a pause
    python tools/run_pipeline.py run --steps 09a:09i     # a range of steps
    python tools/run_pipeline.py run --include-optional  # also the optional steps (none in this release)

Synthetic data (anyone; no private file is read):
    python tools/run_pipeline.py synthetic --work synthetic_run    # generate the synthetic inputs, then every step
    python tools/run_pipeline.py run --synthetic --work synthetic_run --steps 09d   # one step of that synthetic run

Display items from the public aggregate release only (no model is fitted, no patient-level file is read):
    python tools/run_pipeline.py figures  [--aggregates DIR] [--out DIR]   # figures, legends, tables.json
    python tools/run_pipeline.py displays [--aggregates DIR] [--out DIR]   # the same and the review PDF

    python tools/run_pipeline.py list                    # the steps, their entry points, what they do and feed

The private registry is $KCNH2_REGISTRY (default data/private/registry.yaml) and the input configuration
$KCNH2_INPUTS (default config/inputs.yaml). A run stops before it starts if either is missing. In synthetic mode every
step runs with KCNH2_SYNTHETIC=1, the invented registry tests/fixtures/registry.synthetic.yaml and the synthetic input
configuration of the work folder; checks against the study's frozen values are skipped, each with a message.

R with the survival package must be on PATH for steps 05, 09a, 11 and 11b. A run stops before the next step once
--budget seconds have passed (exit 3; run again to continue). Exit 1: a step failed (see logs/<step>.log).
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
V212 = "pipeline/09_site_response_rerun.py"
V212_RESULTS = "{WORK}/results/documented_treatment_v2.12"
# (step id, command, what the step does). Step ids are those of the change log and the equivalence checks.
STEPS = [
    ("00a", ["pipeline/00_variant_features.py", "--covariate-path", "data/raw/features", "--output",
             "data/raw/features/merged_covariates.csv"], "merge the variant-level assay and annotation files"),
    ("00b", ["pipeline/00_ingest_mayo.py", "--timestamp", "20260127"], "USA site workbook to a tidy table"),
    ("00c", ["pipeline/00_ingest_japan.py", "--input-key", "japan_return_march", "--timestamp", "20260331",
             "{JAPAN_MARCH_SUBDIR}"], "first Japanese return (side check of the frozen copy)"),
    ("00d", ["pipeline/00_ingest_japan.py"], "second Japanese return to a tidy table"),
    ("00e", ["pipeline/00_check_france_processed.py"], "French return: rebuild and check the processed file"),
    ("02", ["pipeline/02_treatment_cohort.py"], "four-site treatment cohort: corrections, censoring, index-event rule"),
    ("03", ["pipeline/03_feature_merge.py", "--covariates", "data/raw/features/merged_covariates.csv",
            "--cohort", "data/processed/kcnh2_all_cohorts_combined_20261006_v2.2_ontx_qtc_onbb.csv",
            "--output-dir", "{SURVIVAL_DIR}"], "variant features joined to the cohort"),
    ("04", ["pipeline/04_first_visit_cohort.py", "--out", "results/specialist_care_v2.9"],
     "first-visit cohort: genetic scope, ClinVar groups, USA follow-up from the first visit"),
    ("05", ["pipeline/05_documented_prescription.py", "--out", "results/specialist_care_v2.10"],
     "documented-treatment windows at the USA site and R refits"),
    ("06", ["pipeline/06_documented_treatment.py", "models"], "documented-treatment models (2.11)"),
    ("07", ["pipeline/07_event_timelines.py"], "USA event timelines for the severe-event analysis"),
    ("08", ["pipeline/08_severe_events.py", "--version", "2.11"], "severe-event sensitivity (2.11)"),
    ("09a", [V212, "--stage", "prepare"], "2.12: French site response applied; R refits"),
    ("09b", [V212, "--stage", "models"], "2.12: models"),
    ("09c", [V212, "--stage", "km,clinical_example,imputation", "--jobs", "3"], "2.12: Kaplan-Meier, QTc imputation"),
    ("09d", [V212, "--stage", "bootstrap", "--chunks", "4", "--jobs", "4"], "2.12: common-assay bootstrap"),
    ("09e", [V212, "--stage", "bootstrap_prior", "--chunks", "4", "--jobs", "4"], "2.12: prior-event bootstrap"),
    ("09f", ["pipeline/09_pore_sensitivity.py", "--version", "2.12", "--results", V212_RESULTS], "2.12: pore-region term"),
    ("09g", ["pipeline/09_heldout_sites.py", "--version", "2.12", "--results", V212_RESULTS], "2.12: held-out sites"),
    ("09h", ["pipeline/08_severe_events.py", "--version", "2.12", "--results", V212_RESULTS], "2.12: severe events"),
    ("09i", [V212, "--stage", "assemble"], "2.12: assemble the release summary"),
    ("10", ["pipeline/10_analysis_dataset.py"], "analysis dataset (2.13): Japanese rows from the second return"),
    ("11", ["pipeline/11_figure_values.py"], "2.13 estimates, resampling and R checks: figure_values.json"),
    ("11b", ["pipeline/11_display_values.py"], "every displayed number in one file; every displayed model refitted in R"),
    ("12", ["pipeline/12_displays.py"], "aggregate release; Tables 1-2, S1-S3, Figures 1-3, S1-S5, legends, review PDF"),
]
# Display items each step feeds (directly or as the input of a later step that does). Steps marked "none" rebuild
# results of releases 2.11 and 2.12 that no display item of release 2.13 reads; a synthetic run gives the same
# aggregate release without their outputs. README.md, "Display items", names the module and function of each item.
ALL_ITEMS = "all display items"
FEEDS = {
    "00a": ALL_ITEMS, "00b": ALL_ITEMS, "00c": ALL_ITEMS + " (check of the frozen first Japanese file)",
    "00d": "none (step 10 processes the second Japanese return itself)",
    "00e": ALL_ITEMS + " (check of the frozen French file)", "02": ALL_ITEMS, "03": ALL_ITEMS,
    "04": ALL_ITEMS + " (release 2.9; recorded by 09a)", "05": ALL_ITEMS + " (release 2.10; read by 06)",
    "06": ALL_ITEMS + " (release 2.11; 09a checks against it)",
    "07": "none", "08": "none",
    "09a": ALL_ITEMS + " (France, Italy, USA rows; registry; first-visit row of Figure S4)",
    "09b": ALL_ITEMS + " (writes the release 2.12 rows that step 10 keeps)",
    "09c": "none", "09d": "none", "09e": "none", "09f": "none", "09g": "none", "09h": "none", "09i": "none",
    "10": ALL_ITEMS + " (analysis dataset)",
    "11": "Table 2 C-index; Table S3; Figures 1, 3, S1-S4",
    "11b": ALL_ITEMS + " (only source of Tables 1, S1, S2 and Figures 2, S5)",
    "12": ALL_ITEMS + " (aggregate release and rendering)",
}
# Optional steps run only with --include-optional (exploratory analyses that are not display items; none in this
# release). A new display item needs a model specification, a value in step 11b, a renderer and a display-order entry.
OPTIONAL: set = set()
MKDIR = {"02": ["data/processed"], "07": ["results/documented_treatment_v2.11/exploratory_absolute_risk"]}
COPY = ["pipeline", "src", "r", "tools", "tests", "fonts"]   # fonts: the bundled Liberation Sans (figures, review PDF)
AGGREGATES = Path("aggregates")                 # the published aggregate release of the article (committed)
DISPLAYS = Path("results/displays")


def env_for(work: Path, synthetic: bool) -> dict:
    """Environment of every step: package on the path, fixed hash seed and time zone, synthetic files if asked."""
    env = dict(os.environ)
    env.update(PYTHONPATH=str(work / "src"), MPLBACKEND="Agg", PYTHONDONTWRITEBYTECODE="1", PYTHONHASHSEED="0", TZ="UTC")
    if synthetic:
        env.update(KCNH2_SYNTHETIC="1", KCNH2_REGISTRY=str(work / "tests/fixtures/registry.synthetic.yaml"),
                   KCNH2_INPUTS=str(work / "config/inputs.synthetic.yaml"))
        env.pop("KCNH2_VERIFY", None)
    else:
        env.pop("KCNH2_SYNTHETIC", None)
    return env


def preflight(work: Path, env: dict) -> dict:
    """Load the registry and the input configuration of this mode; return the path parameters of the steps."""
    os.environ.update({k: v for k, v in env.items() if k.startswith("KCNH2_")})
    if "KCNH2_SYNTHETIC" not in env:
        os.environ.pop("KCNH2_SYNTHETIC", None)
    sys.path.insert(0, str(work / "src"))
    from kcnh2_breakthrough import inputs, private_registry

    private_registry.load_registry()
    survival = inputs.path("survival_merged", verify=False).parent
    frozen_march = inputs.entry("japan_processed_march").get("role") == "frozen"
    return {"{SURVIVAL_DIR}": str(survival), "{JAPAN_MARCH_SUBDIR}": "--output-subdir=processed_sidecheck" if frozen_march else ""}


def prepare(work: Path, seed: int) -> None:
    """Copy the code into an empty work folder and write the synthetic inputs there."""
    if (work / "config/inputs.yaml").exists():
        raise SystemExit("the work folder holds a private input configuration; choose an empty folder")
    work.mkdir(parents=True, exist_ok=True)
    for d in COPY:
        if (work / d).exists():
            shutil.rmtree(work / d)
        shutil.copytree(REPO / d, work / d, ignore=shutil.ignore_patterns("__pycache__", "private", "*.pyc"))
    (work / "config").mkdir(exist_ok=True)
    shutil.copy2(REPO / "config/analysis.yaml", work / "config/analysis.yaml")
    subprocess.run([sys.executable, str(work / "tools/make_synthetic_data.py"), "--out", str(work), "--seed", str(seed)],
                   check=True, env=env_for(work, True))
    (work / ".synthetic_state.json").write_text(json.dumps({"done": []}) + "\n")


def _fill(arg: str, work: Path, params: dict) -> str:
    arg = arg.replace("{WORK}", str(work))
    for k, v in params.items():
        arg = arg.replace(k, v)
    return arg


def select(spec: str | None, include_optional: bool = False) -> list:
    """Step ids from 'a:b' ranges and comma lists; all non-optional steps when spec is empty."""
    ids = [s for s, _, _ in STEPS]
    if not spec:
        return [i for i in ids if include_optional or i not in OPTIONAL]
    out = []
    for tok in spec.split(","):
        a, _, b = tok.partition(":")
        out += ids[ids.index(a):ids.index(b or a) + 1]
    return out


def run(work: Path, steps, budget: float, synthetic: bool) -> int:
    """Run the selected steps in order, skipping those already done in this folder."""
    env, t0 = env_for(work, synthetic), time.monotonic()
    try:
        params = preflight(work, env)
    except (FileNotFoundError, ValueError) as exc:
        print(f"ERROR: {exc}")
        return 2
    state_file = work / (".synthetic_state.json" if synthetic else ".pipeline_state.json")
    state = json.loads(state_file.read_text()) if state_file.exists() else {"done": []}
    (work / "logs").mkdir(exist_ok=True)
    for sid, cmd, _ in STEPS:
        if sid not in steps or sid in state["done"]:
            continue
        if time.monotonic() - t0 > budget:
            print(f"PAUSED before step {sid}; run again to continue")
            return 3
        for d in MKDIR.get(sid, []):
            (work / d).mkdir(parents=True, exist_ok=True)
        args = [sys.executable] + [a for a in (_fill(c, work, params) for c in cmd) if a]
        t = time.monotonic()
        with open(work / "logs" / f"{sid}.log", "wb") as log:
            rc = subprocess.run(args, cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
        print(f"step {sid}: exit {rc} ({time.monotonic() - t:.1f} s)")
        if rc != 0:
            print(f"STOPPED at step {sid}; see {work / 'logs' / (sid + '.log')}")
            return 1
        state["done"].append(sid)
        state_file.write_text(json.dumps(state) + "\n")
    print("all selected steps done")
    return 0


def displays(aggregates: Path, out: Path, what: str) -> int:
    """Render the display items from an aggregate release folder alone (figures/displays.py)."""
    env = env_for(REPO, False)
    cmd = [sys.executable, "-m", "kcnh2_breakthrough.figures.displays", "render", "--aggregates", str(aggregates),
           "--out", str(out), "--what", what]
    rc = subprocess.run(cmd, cwd=REPO, env=env).returncode
    print(f"{'figures' if what == 'figures' else 'displays'}: exit {rc}")
    return rc


def main(argv=None) -> int:
    """Command line of the runner."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", nargs="?", default="run",
                    choices=["run", "synthetic", "prepare", "figures", "displays", "status", "list"])
    ap.add_argument("--synthetic", action="store_true", help="synthetic data in a separate work folder (run, prepare, status)")
    ap.add_argument("--work", type=Path, help="work folder (synthetic runs); default: this tree")
    ap.add_argument("--seed", type=int, default=20261203, help="seed of the synthetic data generator")
    ap.add_argument("--steps", help="e.g. 00a:05 or 09a,09b")
    ap.add_argument("--include-optional", action="store_true", help="also run the optional steps (none in this release)")
    ap.add_argument("--aggregates", type=Path, default=AGGREGATES, help="figures, displays: aggregate release folder")
    ap.add_argument("--out", type=Path, default=DISPLAYS, help="figures, displays: output folder")
    ap.add_argument("--budget", type=float, default=float(os.environ.get("KCNH2_SYNTHETIC_BUDGET", "1e9")),
                    help="pause before the next step after this many seconds")
    a = ap.parse_args(argv)
    steps = select(a.steps, a.include_optional)
    if a.command == "list":
        for sid, cmd, what in STEPS:
            print(f"{sid:<4} {cmd[0]:<40} {what}{' (optional)' if sid in OPTIONAL else ''}")
            print(f"{'':<45} feeds: {FEEDS[sid]}")
        return 0
    synthetic = a.synthetic or a.command == "synthetic"
    if a.command in ("figures", "displays"):
        return displays(a.aggregates.expanduser().resolve(), a.out.expanduser().resolve(),
                        "figures" if a.command == "figures" else "all")
    if not synthetic:
        if a.command != "run":
            raise SystemExit(f"{a.command} is for synthetic runs (--synthetic --work DIR)")
        return run(REPO, steps, a.budget, False)
    if a.work is None:
        raise SystemExit("synthetic runs need --work (a separate folder)")
    work = a.work.expanduser().resolve()
    if (work / "config/inputs.yaml").exists() or ((work / "data").exists() and not (work / "data/SYNTHETIC").exists()):
        raise SystemExit(f"{work} holds real inputs or private configuration; use a separate, empty work folder")
    if a.command == "prepare" or (a.command == "synthetic" and not (work / ".synthetic_state.json").exists()):
        prepare(work, a.seed)
        if a.command == "prepare":
            return 0
    if a.command == "status":
        state = json.loads((work / ".synthetic_state.json").read_text())
        print("done:", " ".join(state["done"]) or "-")
        return 0
    return run(work, steps, a.budget, True)


if __name__ == "__main__":
    sys.exit(main())
