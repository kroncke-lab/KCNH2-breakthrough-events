#!/usr/bin/env python3
"""Step 05: documented-treatment windows at the USA site (the rule in force) and the supporting analyses.

Rebuilds every USA patient of the first-visit cohort (step 04) under the rules in force: treatment courses from the
dated regimen entries, follow-up from the later of the course start and the first visit, censored at the course stop,
events on any course start date not counted, and the QTc of the latest ECG on or before entry
(`rules/follow_up.documented_treatment_window`). France, Italy and Japan keep their beta-blocker windows; a French
start imputed from the age at diagnosis is not documented therapy. The R refits of the supporting models follow.
Outputs go to results/specialist_care_v2.10/ (the release that introduced the windows).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

from kcnh2_breakthrough import inputs
from kcnh2_breakthrough import verification
from kcnh2_breakthrough import runtime

from kcnh2_breakthrough.paths import REPO as ROOT
from kcnh2_breakthrough.config import BOOTSTRAP_DRAWS, USA_RECENT_QTC_MAX_LAG_DAYS
from kcnh2_breakthrough.rules import documented_therapy, events as event_rules, follow_up, qtc
from kcnh2_breakthrough.rules.record_corrections import tables, workbook_date
from kcnh2_breakthrough.rules.sites import PRIMARY_TERMS as COV, complete
from kcnh2_breakthrough.rules.time_zero import years

OUT = ROOT / "results/specialist_care_v2.10"
FROZEN = ROOT / "results/specialist_care_v2.9/combined_analysis.csv"
RAW = inputs.path("mayo_workbook", verify=False)
RULES = ROOT / "src/kcnh2_breakthrough/rules"
RULE_FILES = [RULES / f"{name}.py" for name in ("documented_therapy", "follow_up", "index_event", "qtc",
                                                 "record_corrections", "time_zero")]


def sha(path):
    """SHA-256 of a file."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def parse_date(row, column):
    """Date in a USA workbook cell, with the registry correction applied (`record_corrections.workbook_date`)."""
    return workbook_date(row, column, str(row.MAYOID).strip())


def source_audit(original, derived, audit):
    """Availability only: undated event labels are not invented baseline predictors."""
    from kcnh2_breakthrough.models import qtc_imputation   # source-field readers of the non-USA sites
    qp = ROOT / "src/kcnh2_breakthrough/models/qtc_imputation.py"
    env = dict(JAPAN=inputs.path("japan_return_march"), ITALY=inputs.path("milan_workbook"),
               FRANCE=inputs.path("bichat_events"))
    readers = dict(france=qtc_imputation.france_fields, italy=qtc_imputation.italy_fields,
                   japan=qtc_imputation.japan_fields)
    rows = []
    for site in ("france", "italy", "japan"):
        fields = readers[site]()
        sample = original[original.cohort.eq(site) & original.included_primary].merge(fields, on="patient_id", how="left", validate="one_to_one", indicator=True)
        assert sample._merge.eq("both").all()
        rows.append(dict(cohort=site, primary_n=len(sample), primary_events=int(sample.event.sum()),
                         pretreatment_qtc_recorded=int(sample.pre_raw.notna().sum()),
                         drug_name_recorded=int(sample.bb_drug.notna().sum()),
                         qtc_calendar_dates_available=False))
    mayo = audit[audit.original_primary]
    rows.append(dict(cohort="usa", primary_n=len(mayo), primary_events=int(mayo.original_event.sum()),
                     pretreatment_qtc_recorded=int(mayo.pre_bb_qtc_available.sum()),
                     drug_name_recorded=int(mayo.ever_named_bb.sum()), qtc_calendar_dates_available=True))
    pd.DataFrame(rows).to_csv(OUT/"source_availability.csv", index=False)
    it = pd.read_excel(env["ITALY"], sheet_name="Foglio1")
    it["patient_id"] = it.ID.astype(str).str.strip().str.lower()
    ip = original[original.cohort.eq("italy") & original.included_primary & original.event.eq(1)]
    ij = ip.merge(it[["patient_id", "Type of CE on BB", "TYPE of BB at CE"]], on="patient_id", validate="one_to_one")
    types = []
    for site, series in [("usa", original.loc[original.cohort.eq("usa") & original.included_primary & original.event.eq(1), "event_type"]),
                         ("italy", ij["Type of CE on BB"])]:
        for label, n in series.fillna("not recorded").astype(str).str.strip().value_counts().items():
            types.append(dict(cohort=site, source_event_label=label, n=int(n)))
    pd.DataFrame(types).to_csv(OUT/"event_type_audit.csv", index=False)
    return [qp, env["JAPAN"], env["ITALY"], env["FRANCE"]]


def derive_prescription_windows(d):
    """Documented-treatment windows of a cohort in scope: (patients, primary inputs, intervals, USA audit)
    (ANALYSIS_RULES.md, Documented beta-blocker therapy, Start of follow-up, End of follow-up and censoring)."""
    raw = pd.read_excel(RAW, sheet_name="Indel and Missense KCNH2")
    raw.columns = raw.columns.str.strip()
    raw = raw.set_index("MAYOID", drop=False)
    patients, intervals, audits = [], [], []
    imputed_france_starts = tables().FRANCE_BB_START_AT_DIAGNOSIS
    for _, row in d[d.eligible].iterrows():
        rec = row.to_dict()
        rec["key"] = f"{row.cohort}:{row.patient_id}"
        rec["age_per_10y"] = row.entry_age/10
        if row.cohort != "usa":
            imputed_start = row.cohort == "france" and row.patient_id in imputed_france_starts
            if imputed_start:
                continue
            # Italian imported bblocker_name describes the event drug in many rows;
            # the original baseline prescription is audited separately below.
            assert pd.notna(row.bblocker_age_started)
            assert np.isfinite(row.duration_itt) and np.isfinite(row.event_itt)
            rec.update(duration_ignore_stops=row.duration_itt, event_ignore_stops=row.event_itt,
                       treatment_clock_entry=0, qtc_on_prescription=True, qtc_lag_days=np.nan)
            patients.append(rec)
            intervals.append(dict(rec, tstart=0, tstop=row.duration))
            continue
        r = raw.loc[row.patient_id]
        visit, last = parse_date(r, "First Date MJA Visit"), parse_date(r, "Last Date Mayo Followup")
        regimens = [(parse_date(r, f"{s} Treatment Start Date"), r.get(f"{s} Treatment (name)"))
                    for s in documented_therapy.WORKBOOK_REGIMEN_SLOTS]
        undated = [n for date, n in regimens if pd.isna(date) and (documented_therapy.BETA_BLOCKER.search(str(n))
                                                                   or documented_therapy.NO_BETA_BLOCKER.search(str(n)))]
        courses = documented_therapy.treatment_courses(regimens)
        events, ecgs = [], []
        for s in event_rules.EVENT_SLOTS:
            date = parse_date(r, f"{s} Event Date")
            col = next(c for c in raw if c.startswith(f"{s} Event Type"))
            if pd.notna(date):
                events.append((date, str(r[col]).strip(), s))
        for s in qtc.ECG_SLOTS:
            date, q = parse_date(r, f"{s} QTc Date"), pd.to_numeric(r.get(f"{s} QTc"), errors="coerce")
            if qtc.usable_ecg(date, q):
                ecgs.append((date, float(q), s))
        w = follow_up.documented_treatment_window(courses, events, ecgs, visit, last)
        reason = "undated treatment change" if undated else ""
        if not reason and w is None:
            if not courses:
                reason = "no documented beta-blocker course"
            elif any(b == visit for _, b in courses):
                reason = "stopped at specialist entry; no later positive treated follow-up"
            elif all(a >= last for a, _ in courses):
                reason = "treatment starts at or after last follow-up"
            else:
                reason = "no documented course overlapping follow-up"
        audits.append(dict(patient_id=row.patient_id, original_primary=row.included_primary, original_event=row.event,
                           ever_named_bb=any(documented_therapy.BETA_BLOCKER.search(str(n)) for _, n in regimens),
                           pre_bb_qtc_available=bool(courses and any(q[0] <= courses[0][0] for q in ecgs)),
                           courses=len(courses), stops_during_followup=sum(visit < b <= last for _, b in courses),
                           reason=reason, original_qtc_date=row.qtc_date,
                           excluded_index_events=w["qualifying_events_on_start_days"] if w else 0))
        if reason:
            continue
        pieces = w.pop("intervals")
        rec.update(w)
        rec["qtc_original_ms"] = w["qtc_baseline"]
        rec["qtc_per_10ms"] = qtc.per_10ms(w["qtc_baseline"])
        rec["entry_age"] = years((w["entry"]-parse_date(r, "Date of birth")).days)
        rec["age_per_10y"] = rec["entry_age"]/10
        patients.append(rec)
        for left, right, event in pieces:
            intervals.append(dict(rec, tstart=years((left-w["entry"]).days),
                                  tstop=years((right-w["entry"]).days), event=event))
    strict = pd.DataFrame(patients)
    strict["included_strict"] = complete(strict, COV) & strict.duration.gt(0)
    primary = d[d.included_primary].copy()
    primary["key"] = primary.cohort+":"+primary.patient_id
    primary["age_per_10y"] = primary.entry_age/10
    ids = set(strict.loc[strict.included_strict, "key"])
    interval_data = pd.DataFrame(intervals)
    interval_data = interval_data[interval_data.key.isin(ids)]
    audit = pd.DataFrame(audits)
    return strict, primary, interval_data, audit


def build():
    """Derive the documented-prescription windows at the USA site and write the release 2.10 analysis files, flow and
    provenance (ANALYSIS_RULES.md, Documented beta-blocker therapy).
    """
    OUT.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(FROZEN, low_memory=False)
    verification.check("v2_10.frozen_primary", [int(d.included_primary.sum()), int(d.loc[d.included_primary, "event"].sum())])
    strict, primary, interval_data, audit = derive_prescription_windows(d)
    strict.to_csv(OUT/"documented_prescription_patients.csv", index=False)
    primary.to_csv(OUT/"primary_age_inputs.csv", index=False)
    interval_data.to_csv(OUT/"documented_prescription_intervals.csv", index=False)
    audit.to_csv(OUT/"mayo_treatment_audit.csv", index=False)
    extra_sources = source_audit(d, strict, audit)
    flow = []
    for site in ("france", "italy", "japan", "usa"):
        a, b = d[d.eligible & d.cohort.eq(site)], strict[strict.cohort.eq(site)]
        p = b[b.included_strict]
        flow.append(dict(cohort=site, source_eligible=len(a), documented_window=len(b),
                         missing_covariates=len(b)-len(p), analysed=len(p), events=int(p.event.sum()),
                         person_years=p.duration.sum(), original_primary=int(a.included_primary.sum()),
                         missing_age=int(p.entry_age.isna().sum()),
                         qtc_known_on_treatment=int(p.qtc_on_prescription.sum()),
                         mayo_qtc_within_365_days=int(p.qtc_lag_days.le(USA_RECENT_QTC_MAX_LAG_DAYS).sum()) if site == "usa" else None))
    pd.DataFrame(flow).to_csv(OUT/"cohort_flow.csv", index=False)
    # This version's protocol, frozen verbatim (the section of the analysis specification fixed before the fits).
    protocol = (ROOT/"src/kcnh2_breakthrough/dataset/protocols/documented_prescription.md").read_text(encoding="utf-8")
    sources = [FROZEN, RAW, *RULE_FILES, Path(__file__), ROOT/"r/fit_documented_prescription.R", *extra_sources]
    manifest = dict(protocol=protocol, protocol_sha256=hashlib.sha256(protocol.encode()).hexdigest(),
                    input_sha256={inputs.label(p):sha(p) for p in sources},
                    private_configuration_sha256=inputs.private_configuration(),
                    primary_unchanged=True, pore_adjustment="deferred",
                    prescription_is_not_adherence=True)
    (OUT/"provenance.json").write_text(json.dumps(manifest, indent=2)+"\n")
    return strict


def main():
    """Step 05: derive the prescription windows, then refit the supporting models in R."""
    global OUT
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUT, help="Output directory; use a temporary path for verification")
    parser.add_argument("--bootstrap", type=int, default=BOOTSTRAP_DRAWS)
    parser.add_argument("--derive-only", action="store_true")
    args = parser.parse_args()
    OUT = args.out
    build()
    if not args.derive_only:
        env = {**os.environ, **verification.r_env(["v2_10.r_primary_reference_hr", "r.ambiguous_event_labels"])}
        subprocess.run([runtime.require_rscript(), "--vanilla", str(ROOT/"r/fit_documented_prescription.R"), str(OUT), str(args.bootstrap)],
                       check=True, env=env)
    print(pd.read_csv(OUT/"cohort_flow.csv").to_string(index=False))


if __name__ == "__main__":
    main()
