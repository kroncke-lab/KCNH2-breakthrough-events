#!/usr/bin/env python3
"""Steps 09a-09e and 09i: release 2.12, the documented-treatment analysis with the French site's answers applied."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import pandas as pd

from kcnh2_breakthrough.dataset import documented_prescription, first_visit_cohort, registry
from kcnh2_breakthrough.models import documented_treatment as treated
from kcnh2_breakthrough.rules import site_response
from kcnh2_breakthrough.ingest.clinvar import SNAPSHOT
from kcnh2_breakthrough.models import qtc_imputation as qtc
from kcnh2_breakthrough import verification
from kcnh2_breakthrough import runtime
from kcnh2_breakthrough import inputs as input_config
from kcnh2_breakthrough.config import BOOTSTRAP_DRAWS

ROOT = first_visit_cohort.ROOT
PREVIOUS = ROOT / "results/documented_treatment_v2.11"
OUTPUT = ROOT / "results/documented_treatment_v2.12"
MODELS = Path(__file__).resolve().parent
R_FIT = ROOT / "r/fit_documented_prescription.R"
SUPPLEMENTS = (
    "pore_sensitivity", "heldout_sites", "severe_events",
)


def digest(path):
    """SHA-256 of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_treated_changes(strict):
    """Pair records across releases before fitting; every timed endpoint must agree."""
    old = pd.read_csv(PREVIOUS / "combined_analysis.csv", low_memory=False).set_index("key", verify_integrity=True)
    new = strict.set_index("key", verify_integrity=True).sort_index()
    old = old.sort_index()
    clinical = ["cohort", "patient_id", "duration", "event", "qtc_per_10ms", "sex_numeric",
                "entry_age", "bblocker_age_started", "duration_ignore_stops", "event_ignore_stops",
                "qtc_on_prescription", "treatment_clock_entry"]
    pd.testing.assert_frame_equal(old[clinical], new[clinical], check_dtype=False, rtol=1e-12, atol=1e-12)
    changed = new.index[old.variant_id.ne(new.variant_id)]
    # The site response must change exactly the expected identities (private expected values).
    verification.check("v2_12.changed_identities", [[new.at[k, "cohort"], old.at[k, "variant_id"], new.at[k, "variant_id"],
                                                    new.at[k, "event"]] for k in changed])
    others = new.index.difference(changed)
    fields = ["variant_id", "peak_tail", "traff_score", "clinvar_binary", "included_strict"]
    pd.testing.assert_frame_equal(old.loc[others, fields], new.loc[others, fields],
                                 check_dtype=False, rtol=1e-12, atol=1e-12)
    common = new.included_strict & new.traff_score.notna()
    verification.check("v2_12.common_assay_unchanged", bool(common.equals(old.included_common)))
    verification.check("v2_12.changed_identities_complete_case", [[bool(old.at[k, "included_strict"]),
                                                                  bool(new.at[k, "included_strict"])] for k in changed])


def prepare(out):
    """Prepare stage: rebuild the analysis set with the French site response, write the registry inventory and census,
    refit the reference models in R and record the inputs (ANALYSIS_RULES.md, Additional variants and unresolved
    variant identity).
    """
    upstream = out / "upstream"
    upstream.mkdir()
    combined, _ = first_visit_cohort.build_inputs(site_response_applied=True)
    inventory = registry.registry_inventory(combined, site_response_applied=True)
    inventory.to_csv(out / "source_eligibility.csv", index=False)
    registry.census(inventory, combined).to_csv(out / "site_census.csv", index=False)
    strict, primary, intervals, _ = documented_prescription.derive_prescription_windows(combined)
    check_treated_changes(strict)
    strict.to_csv(upstream / "documented_prescription_patients.csv", index=False)
    # Supply R only the columns needed for the independent Cox checks.
    r_fields = ["key", "cohort", "variant_id", "sex_numeric", "qtc_per_10ms", "peak_tail",
                "duration", "event", "entry_age", "age_per_10y", "event_type"]
    primary[r_fields].to_csv(upstream / "primary_age_inputs.csv", index=False)
    intervals[r_fields + ["tstart", "tstop"]].to_csv(upstream / "documented_prescription_intervals.csv", index=False)
    env = {**os.environ, **verification.r_env(["v2_12.r_primary_n", "v2_12.r_primary_events", "v2_12.r_documented_n",
                                               "v2_12.r_documented_events", "r.ambiguous_event_labels"])}
    subprocess.run([runtime.require_rscript(), "--vanilla", str(R_FIT), str(upstream), str(BOOTSTRAP_DRAWS), "2.12"], check=True, env=env)
    inputs = [
        site_response.SOURCE, registry.FRANCE_SRC, registry.FRANCE_RETURN, registry.JAPAN_SRC, qtc.JAPAN, qtc.ITALY,
        first_visit_cohort.RAW, first_visit_cohort.META, first_visit_cohort.CURRENT, first_visit_cohort.FEATURES, SNAPSHOT,
        ROOT / "data/raw/features/Q12809.alpha.missense.txt", PREVIOUS / "combined_analysis.csv",
        ROOT / "results/specialist_care_v2.9/cohort_flow.csv",
        Path(registry.__file__), Path(documented_prescription.__file__), Path(first_visit_cohort.__file__),
        Path(treated.__file__), Path(qtc.__file__), Path(__file__), R_FIT,
        MODELS / "documented_treatment_resampling.py", MODELS / "documented_treatment_summary.py",
        *[MODELS / f"{module}.py" for module in SUPPLEMENTS],
    ]
    package = ROOT / "src/kcnh2_breakthrough"
    inputs += [package / "ingest/clinvar.py", *sorted((package / "rules").glob("*.py"))]   # every rule module
    provenance = dict(spec="2.12", transcript="NM_000238.4", previous_spec="2.11",
                      source_sha256={input_config.label(p): digest(p) for p in inputs},
                      private_configuration_sha256=input_config.private_configuration(),
                      upstream_sha256={p.name: digest(p) for p in sorted(upstream.glob("*.csv"))})
    (upstream / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")


def run_stage(out, stage, chunk=0, chunks=1):
    """Run one release 2.11 results stage on the release 2.12 inputs in `out`."""
    treated.run_stage(stage, out=out, census=out / "site_census.csv", source=out / "upstream",
                      version="2.12", chunk=chunk, chunks=chunks)


def build(out, jobs):
    """Build the whole release 2.12 in `out`: prepare, models, the parallel stages, the three supplements, assemble.
    """
    prepare(out)
    run_stage(out, "models")
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        tasks = [pool.submit(run_stage, out, stage) for stage in ("km", "clinical_example", "imputation")]
        for stage in ("bootstrap", "bootstrap_prior"):
            for chunk in range(4):
                tasks.append(pool.submit(run_stage, out, stage, chunk, 4))
        for task in tasks:
            task.result()
    for module in SUPPLEMENTS:
        subprocess.run([sys.executable, "-m", f"kcnh2_breakthrough.models.{module}", "--version", "2.12",
                        "--results", str(out)], check=True)
    run_stage(out, "assemble")


STAGES = ("prepare", "models", "km", "clinical_example", "imputation", "bootstrap", "bootstrap_prior",
          "supplements", "assemble")
PARALLEL = {"km", "clinical_example", "imputation", "bootstrap", "bootstrap_prior"}


def run_stages(out, stages, *, chunk=None, chunks=4, jobs=1):
    """Run named stages in place in `out`, so that a rebuild can proceed in short steps:

        --stage prepare                                  (creates OUT, which must not exist; runs the R checks)
        --stage models
        --stage km,clinical_example,imputation --jobs 3
        --stage bootstrap --chunks 4 --jobs 4            (or one chunk: --chunk K --chunks 4)
        --stage bootstrap_prior --chunks 4 --jobs 4
        --stage supplements
        --stage assemble

    Results equal a single full build: bootstrap draws are keyed by chunk and draw index."""
    tasks = []
    for stage in stages:
        if stage in ("bootstrap", "bootstrap_prior"):
            tasks += [(stage, c, chunks) for c in ([chunk] if chunk is not None else range(chunks))]
        else:
            tasks.append((stage, None, None))
    if jobs > 1 and len(tasks) > 1 and all(t[0] in PARALLEL for t in tasks):
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for task in [pool.submit(_one_stage, out, *t) for t in tasks]:
                task.result()
        return
    for t in tasks:
        _one_stage(out, *t)


def _one_stage(out, stage, chunk, chunks):
    if stage == "prepare":
        out.mkdir(parents=True, exist_ok=False)
        prepare(out)
    elif stage == "supplements":
        for module in SUPPLEMENTS:
            subprocess.run([sys.executable, "-m", f"kcnh2_breakthrough.models.{module}", "--version", "2.12",
                            "--results", str(out)], check=True)
    elif chunk is not None:
        run_stage(out, stage, chunk, chunks)
    else:
        run_stage(out, stage)


def main():
    """Steps 09a-09e and 09i: run named stages in place, or build the whole release in a temporary folder and save or
    verify it.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUTPUT, help="Completed release or verification directory")
    parser.add_argument("--jobs", type=int, default=4, help="Workers for independent analysis stages")
    parser.add_argument("--stage", help="Comma-separated stages to run in place in --out (" + ", ".join(STAGES) +
                        "). Without --stage the whole release is built in a temporary folder, then saved or verified.")
    parser.add_argument("--chunk", type=int, help="One bootstrap chunk (default: all chunks)")
    parser.add_argument("--chunks", type=int, default=4, help="Number of bootstrap chunks")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.stage:
        stages = [x.strip() for x in args.stage.split(",") if x.strip()]
        unknown = [x for x in stages if x not in STAGES]
        if unknown:
            parser.error(f"unknown stage(s) {unknown}; choose from {', '.join(STAGES)}")
        run_stages(args.out.resolve(), stages, chunk=args.chunk, chunks=args.chunks, jobs=args.jobs)
        return
    dest = args.out.resolve()
    if dest.exists() and any(dest.iterdir()):
        summary = dest / "summary.json"
        if not summary.is_file() or json.loads(summary.read_text()).get("spec") != "2.12":
            parser.error("Output already contains files from another analysis")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".bichat-build-", dir=dest.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        build(stage, args.jobs)
        if dest.exists() and any(dest.iterdir()):
            # Rebuild in isolation, then verify the published analysis. Never mix partial releases.
            for path in sorted(stage.rglob("*")):
                if path.is_file():
                    prior = dest / path.relative_to(stage)
                    if not prior.is_file() or digest(path) != digest(prior):
                        raise ValueError(f"Rebuild differs at {path.relative_to(stage)}. Use a separate --out to inspect it.")
            print(f"Verified the existing v2.12 release in {dest}")
        else:
            stage.replace(dest)
            print(f"Saved the completed v2.12 release in {dest}")


if __name__ == "__main__":
    main()
