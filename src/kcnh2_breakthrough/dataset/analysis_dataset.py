#!/usr/bin/env python3
"""Step 10: the analysis dataset (release 2.13): the Japanese rows rebuilt from the second Japanese return.

The Japanese rows follow the rules in force: the treatment cohort builder (`dataset/treatment_cohort.py`) applied to
the second return, the scope of the registry inventory, the variant features (`dataset/feature_merge_legacy.py`
cleaning, `rules/exposure.py`) and the ClinVar groups. Earlier rows kept: the France, Italy and USA rows are copied
unchanged from the release 2.12 analysis file (step 09a), which applied the same rules; a one-pass build of all four
sites is deferred. Also writes the cell-by-cell changes between the two Japanese returns and the site queries.
"""
from __future__ import annotations

import argparse
import json
import re
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from kcnh2_breakthrough.dataset import treatment_cohort as cohort
from kcnh2_breakthrough.models import documented_treatment as treated
from kcnh2_breakthrough.ingest.clinvar import annotate_frame, SNAPSHOT
from kcnh2_breakthrough.ingest.japan import COLLABORATION_SHEET, JapanCohortProcessor
from kcnh2_breakthrough import inputs
from kcnh2_breakthrough.dataset.feature_merge_legacy import EventCounter, load_and_merge_data
from kcnh2_breakthrough.rules import genetic_scope
from kcnh2_breakthrough.rules.exposure import current_loss_per_10pct
from kcnh2_breakthrough.rules.record_corrections import prepare_japan
from kcnh2_breakthrough.rules.sites import PRIMARY_TERMS, complete
from kcnh2_breakthrough.rules.variant_labels import canonical_label, peak_tail_table

ROOT = cohort.REPO
PARENT = ROOT / "results/documented_treatment_v2.12"
OUT = ROOT / "results/documented_treatment_v2.13"
FEATURES = ROOT / "data/raw/features/merged_covariates.csv"
RECEIPT = inputs.path("japan_receipt", verify=False)
# The two dated returns (first, then second); file names and SHA-256 pins are in the private input configuration.
SOURCE_INPUTS = ("japan_return_march", "japan_return_november")
NOVEMBER = inputs.path("japan_return_november", verify=False)
SOURCE_KEYS = ["Center_Study_Name", "Study_ID"]
CLINICAL = ["QTc_Baseline_Pre_BB", "QTc_on_Beta_Blocker", "Beta_Blocker_Name", "Age_at_BB_Start",
            "Age_at_1st_Event_Post_BB", "Age_at_Last_Follow_up", "Age_at_Appropriate_ICD_Shock"]


def verify_receipt():
    """Confirm the raw Japan source receipt matches the pinned workbooks on disk."""
    if not RECEIPT.is_file():
        raise FileNotFoundError(f"Missing Japan source receipt: {RECEIPT}")
    receipt = json.loads(RECEIPT.read_text())
    entries = {w["file"]: w["sha256"] for w in receipt.get("workbooks", [])}
    for key in SOURCE_INPUTS:
        expected = inputs.require_pin(key)
        if entries.get(inputs.name(key)) != expected:
            raise ValueError(f"Receipt hash mismatch for {key}")
        if treated.sha(inputs.path(key, verify=False)) != expected:
            raise ValueError(f"Workbook differs from the dated source: {key}")


def parse_bb_regimen(text):
    """(agent at the start, later agents) of a Japanese beta-blocker regimen text such as "A -> B"; agent names as in
    the documented-treatment models."""
    if pd.isna(text) or not str(text).strip():
        return "unnamed beta-blocker", ""
    parts = [p.strip() for p in re.split(r"→|->", str(text)) if p.strip()]
    parsed = []
    for part in parts:
        found = treated.agents_in(part)
        if found:
            parsed.extend(found)
    if not parsed:
        return "unnamed beta-blocker", ""
    start = parsed[0]
    later = ";".join(dict.fromkeys(a for a in parsed[1:] if a != start))
    return start, later


def source_changes():
    """Verify the same genetic registry and compare the named clinical cells by source key."""
    verify_receipt()
    sheets = []
    for key in SOURCE_INPUTS:
        sheet = pd.read_excel(inputs.path(key, verify=False), sheet_name=COLLABORATION_SHEET)
        sheet["source_excel_row"] = sheet.index + 2
        sheets.append(sheet.set_index(SOURCE_KEYS, verify_integrity=True).sort_index())
    old, new = sheets
    # The final, unheaded field is the same site note in both templates.
    stable = [c for c in old if c not in CLINICAL + ["施設Local ＃", "source_excel_row"]
              and not c.startswith("Unnamed:")]
    pd.testing.assert_frame_equal(old[stable], new[stable], check_dtype=False)
    pd.testing.assert_frame_equal(old.filter(regex="^Unnamed:").set_axis(["note"], axis=1),
                                  new.filter(regex="^Unnamed:").set_axis(["note"], axis=1))
    rows = []
    for field in CLINICAL:
        changed = ~(old[field].eq(new[field]) | (old[field].isna() & new[field].isna()))
        for key in new.index[changed]:
            rows.append(dict(zip(SOURCE_KEYS, key), field=field, old_value=old.at[key, field],
                             new_value=new.at[key, field], source_excel_row=new.at[key, "source_excel_row"]))
    return pd.DataFrame(rows)


def inventory_and_fields(processed):
    """Registry inventory and source fields of the Japanese carriers from a processed Japanese return."""
    raw = pd.read_csv(processed, low_memory=False)
    jp, _ = prepare_japan(raw, genetic_scope.reference())
    jp = jp.loc[jp._exclusion.isna()].set_index("id", verify_integrity=True)
    inventory = pd.read_csv(PARENT / "source_eligibility.csv", low_memory=False)
    mask = inventory.cohort.eq("japan")
    previous = inventory.loc[mask].set_index("patient_id", verify_integrity=True)
    if set(jp.index) != set(previous.index):
        raise ValueError("Japanese source population has changed; genetic scope must be reconciled")
    # Alleles and additional-variant notes were verified against March in source_changes().
    inventory.loc[mask, "documented_treatment"] = inventory.loc[mask, "patient_id"].map(jp.age_bb_start_num.notna())
    return inventory, jp


def japan_patients(processed, inventory, jp, work):
    """Japanese patients followed during documented therapy, rebuilt with the rules in force from a processed return
    (ANALYSIS_RULES.md, Documented beta-blocker therapy, Start of follow-up). Only the Japanese rows of the four-site
    build are used.
    """
    all_rows, _ = cohort.build(japan_source=processed)
    registered = inventory.loc[inventory.cohort.eq("japan")].set_index("patient_id")
    rows = all_rows.loc[all_rows.cohort.eq("japan") & all_rows.patient_id.isin(registered.index)].copy()
    if rows.patient_id.duplicated().any() or set(rows.patient_id) != set(registered.index):
        raise ValueError("Source registry and harmonized Japan IDs do not match")
    rows["duration_itt"], rows["event_itt"] = rows[cohort.D], rows[cohort.E]
    rows[cohort.D], rows[cohort.E] = rows.duration_on_tx, rows.event_on_tx
    rows["qtc"] = rows.qtc_onbb
    in_scope = rows.patient_id.map(registered.in_scope)
    observed = in_scope & rows.v2_exclusion_code.isna() & rows[cohort.D].gt(0)
    source_rows = rows.loc[observed].copy()
    if (source_rows[cohort.D] > source_rows.duration_itt).any():
        raise ValueError("On-treatment observation exceeds the recorded follow-up")
    source_path = work / "japan_windows.csv"
    source_rows.to_csv(source_path, index=False)
    d = load_and_merge_data(FEATURES, source_path, work, EventCounter(), save_cleaned=False)
    if len(source_rows) != len(d):
        raise ValueError("Japan analysis cleaning removed a carrier with eligible follow-up")
    d["patient_id"] = d.patient_id.astype(str)
    d["variant_id"] = d.variant_id.map(canonical_label)
    key = d.variant_id.str.strip().str.upper()
    d["peak_tail_raw"] = key.map(peak_tail_table(pd.read_csv(FEATURES)))
    d["peak_tail"] = current_loss_per_10pct(d.peak_tail_raw)
    d = annotate_frame(d)
    for col in ["is_missense", "is_inframe", "in_scope", "additional_variant_note", "peak_tail_measured",
                "explanatory_second_variant", "identity_unresolved", "scope_exclusion"]:
        d[col] = d.patient_id.map(registered[col])
    if not d.variant_id.equals(d.patient_id.map(registered.variant_id)):
        raise ValueError("Japan analytic allele disagrees with the adjudicated registry")
    d["duration"], d["event"] = d[cohort.D], d[cohort.E]
    d["duration_ignore_stops"], d["event_ignore_stops"] = d.duration_itt, d.event_itt
    d["entry_age"] = d["age_at_analysis_entry"] = d.bblocker_age_started
    d["age_per_10y"] = d.entry_age / 10
    d["eligible"] = d["eligible_before_scope"] = d["ever_bb"] = d["qtc_on_prescription"] = True
    d["treatment_clock_entry"] = 0
    d["clinic_entry_verified"] = False
    d["window_basis"] = "beta-blocker start, taken as initiation of care at the site (assumed; site to confirm)"
    d["qt_measurement_basis"] = "on-beta-blocker QTc; measurement date unavailable"
    d["key"] = "japan:" + d.patient_id
    d["included_primary"] = d["included_strict"] = complete(d, PRIMARY_TERMS)
    d["included_common"] = d.included_primary & d.traff_score.notna()
    parsed_agents = d.bblocker_name.map(parse_bb_regimen)
    d["bb_agent_at_start"] = parsed_agents.map(lambda x: x[0])
    d["bb_later_agents"] = parsed_agents.map(lambda x: x[1])
    d["bb_two_agents_same_start_date"] = False
    for col in ["source_excel_row", "age_at_1st_event_post_bb", "age_at_appropriate_icd_shock", "age_at_last_fu"]:
        d[col] = d.patient_id.map(jp[col])
    return d


def build(out, *, publish_processed=False):
    """Build the analysis dataset: the release 2.12 rows of France, Italy and the USA plus the Japanese rows from the
    second return, with the source-change and query tables and the primary fit.
    """
    changes = source_changes()
    changes.to_csv(out / "japan_source_changes.csv", index=False)
    with TemporaryDirectory(dir=out) as directory:
        work = Path(directory)
        proc_dir = work / "processed"
        proc_dir.mkdir()
        # Keep build() isolated from data/raw/events/processed/ during tests and --out staging.
        processor = JapanCohortProcessor(NOVEMBER.parent, revised_filename=NOVEMBER.name, output_subdir=str(proc_dir))
        processed = processor.save_processed(processor.process(), timestamp="20261130")
        inventory, jp = inventory_and_fields(processed)
        source_rows = len(pd.read_csv(processed, low_memory=False))
        inventory.to_csv(out / "source_eligibility.csv", index=False)
        japan = japan_patients(processed, inventory, jp, work)
        processed_sha = treated.sha(processed)
        published_processed = inputs.path("japan_processed_november", verify=False)
        if publish_processed:
            published_processed.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(processed, published_processed)
    start = jp.age_bb_start_num
    shock = pd.to_numeric(jp.age_at_appropriate_icd_shock, errors="coerce")
    last = pd.to_numeric(jp.age_at_last_fu, errors="coerce")
    redcap = jp.redcap_id.astype("string").str.strip()
    valid_redcap = redcap.notna() & redcap.ne("") & redcap.str.lower().ne("none")
    dup_redcap = valid_redcap & redcap.duplicated(keep=False)
    primary_ids = set(japan.loc[japan.included_primary, "patient_id"])
    issues = pd.DataFrame({
        "icd_shock_with_icd_placed_zero": shock.notna() & pd.to_numeric(jp.icd_placed, errors="coerce").eq(0),
        "followup_before_start": last.lt(start),
        "unknown_returned_start": jp.age_at_start_of_beta_blocker.notna() & start.isna(),
        "registry_start_differs": jp.registry_bb_start_age.notna() & start.notna() & jp.registry_bb_start_age.ne(start),
        "duplicate_redcap_id": dup_redcap,
        "in_primary_analysis": jp.index.isin(primary_ids),
    }, index=jp.index)
    flag_cols = ["icd_shock_with_icd_placed_zero", "followup_before_start", "unknown_returned_start",
                 "registry_start_differs", "duplicate_redcap_id"]
    query_fields = ["source_excel_row", "center_study", "redcap_id", "protein", "age_at_diagnosis",
                    "icd_placed", "age_at_appropriate_icd_shock", "age_at_1st_event_post_bb",
                    "age_at_last_fu", "age_at_start_of_beta_blocker", "registry_bb_start_age"]
    jp[query_fields].join(issues).loc[issues[flag_cols].any(axis=1)].to_csv(out / "japan_source_queries.csv")
    previous = pd.read_csv(PARENT / "combined_analysis.csv", low_memory=False)
    d = pd.concat([previous.loc[previous.cohort.ne("japan")], japan], ignore_index=True)
    if not d.key.is_unique or not d.duration.gt(0).all() or not d.event.isin([0, 1]).all():
        raise ValueError("Invalid patient key or treatment window")
    if not np.allclose(d.peak_tail, current_loss_per_10pct(d.peak_tail_raw)):
        raise ValueError("peak_tail and peak_tail_raw are out of sync")
    d.to_csv(out / "combined_analysis.csv", index=False)
    main = d.loc[d.included_primary]
    fit, _, _ = treated.fit(main)
    japan_scope = inventory.loc[inventory.cohort.eq("japan") & inventory.in_scope]
    query_counts = {k: int(issues[k].sum()) for k in flag_cols}
    query_counts["duplicate_redcap_id_in_primary"] = int((issues.duplicate_redcap_id & issues.in_primary_analysis).sum())
    input_hashes = {inputs.label(p): treated.sha(p) for p in [
        inputs.path("japan_return_march", verify=False), NOVEMBER, RECEIPT, cohort.ALPHA_MISSENSE, FEATURES, SNAPSHOT,
        PARENT / "source_eligibility.csv", PARENT / "combined_analysis.csv"]}
    input_hashes[inputs.label(inputs.path("japan_processed_november", verify=False))] = processed_sha
    summary = dict(spec="2.13", stage="working cohort and primary fit",
                   treated_followup=len(d), events_before_missingness=int(d.event.sum()),
                   primary=dict(patients=len(main), events=int(main.event.sum()), variants=main.variant_id.nunique(),
                                **treated.hr(fit, "peak_tail")),
                   japan=dict(source_rows=source_rows, registry_carriers=len(jp), in_scope=len(japan_scope),
                              documented_start=int(japan_scope.documented_treatment.sum()),
                              followup=len(japan), events=int(japan.event.sum()), primary=int(japan.included_primary.sum()),
                              primary_events=int(japan.loc[japan.included_primary, "event"].sum())),
                   source_changes=changes.field.value_counts().to_dict(), source_queries=query_counts,
                   input_sha256=input_hashes, private_configuration_sha256=inputs.private_configuration())
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


def main():
    """Step 10: write the release 2.13 analysis dataset and its summary."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--overwrite", action="store_true",
                        help="Atomically replace top-level v2.13 cohort files in --out when updated")
    args = parser.parse_args()
    dest = args.out.resolve()
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent, prefix=".japan-build-") as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        build(stage, publish_processed=(dest == OUT.resolve()))
        if dest.exists() and any(dest.iterdir()):
            expected = {p.name: treated.sha(p) for p in stage.iterdir()}
            if args.overwrite:
                for p in stage.iterdir():
                    p.replace(dest / p.name)
                print(f"Updated v2.13 working cohort in {dest}")
            elif any(not (dest / name).is_file() or treated.sha(dest / name) != digest for name, digest in expected.items()):
                raise ValueError("Existing output differs from the rebuild; pass --overwrite or use a separate --out directory")
            else:
                print(f"Verified v2.13 working cohort in {dest}")
        else:
            stage.replace(dest)
            print(f"Saved v2.13 working cohort in {dest}")


if __name__ == "__main__":
    main()
