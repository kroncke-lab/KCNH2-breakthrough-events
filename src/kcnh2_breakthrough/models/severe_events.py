"""Steps 08 and 09h: severe-event sensitivity analysis at the two sites that record event type (releases 2.11 and
2.12; no display item).

Question: does peak tail current loss also predict the more severe breakthrough events?
Event type is recorded per event only at Mayo (dated slots) and Milan ('Type of CE on BB', first on-BB
event only); Japan and France are left out. Uses the documented-treatment primary frame, predictors and clocks.

Endpoints
- strict: Mayo SCA/ACA/SCD or VF-labelled event (incl. VF-terminating shock); Italy ACA.
- broad:  strict + generic ICD shock and TdP (Mayo); Italy ACA + ICD shock.
Mayo follow-up continues past a first non-severe event (reconstructed in the ICD-utility audit,
icd_mayo_patients.csv). Italy records only the first on-treatment event, so a first syncope is
censored at its time (a later severe event cannot be seen there).

Usage: python pipeline/08_severe_events.py [--version 2.12 --results DIR]
Output: exploratory_severe_events/ in the selected release (default 2.11).
"""
import argparse
from pathlib import Path
import json, hashlib, warnings
import numpy as np, pandas as pd
import sys
from lifelines import CoxPHFitter

from kcnh2_breakthrough import inputs
from kcnh2_breakthrough import verification

from kcnh2_breakthrough.paths import REPO as ROOT


def main():
    """Refit the model for severe events at the two sites that record event type (Figure S4; ANALYSIS_RULES.md,
    Sensitivity analyses).
    """
    warnings.filterwarnings("ignore")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", choices=["2.11", "2.12"], default="2.11")
    parser.add_argument("--results", type=Path, help="directory containing this release's combined analysis and model metrics")
    args = parser.parse_args()
    RELEASE = ROOT / "results" / f"documented_treatment_v{args.version}"
    RES = args.results or RELEASE
    SRC = RES / "combined_analysis.csv"
    FROZEN = ROOT / "results/documented_treatment_v2.11"
    MAYO = FROZEN / "exploratory_absolute_risk/icd_mayo_patients.csv"
    MILAN = inputs.path("milan_workbook", verify=False)
    OUT = RES / "exploratory_severe_events"
    X = ["sex_numeric", "qtc_per_10ms", "peak_tail"]

    def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

    d = pd.read_csv(SRC, low_memory=False)
    p = d[d.included_primary.eq(True)].copy()
    expected = pd.read_csv(RES / "model_metrics.csv").set_index("model_id").loc["primary"]
    assert (len(p), int(p.event.sum())) == (expected.n, expected.events)

    # Mayo: strict/broad endpoints with follow-up beyond non-severe events
    m = pd.read_csv(MAYO, low_memory=False)
    if args.version == "2.12":
        # The Bichat release changes only French records. Verify the existing Mayo
        # endpoint reconstruction and every Mayo risk interval before reusing it.
        source_hashes = json.loads((MAYO.parent / "icd_source_audit.json").read_text())["source_hashes"]
        raw_mayo = inputs.path("mayo_workbook")
        if sha(raw_mayo) != source_hashes[inputs.label(raw_mayo)]:
            raise ValueError("Mayo source changed since the severe endpoints were reconstructed")
        frozen_hashes = json.loads((FROZEN / "exploratory_severe_events/summary.json").read_text())["inputs"]
        if sha(MAYO) != frozen_hashes[inputs.label(MAYO)]:
            raise ValueError("Frozen Mayo endpoint reconstruction changed")
        fields = ["patient_id", "entry", "exit", "course_start", "course_stop", "last_mayo_followup",
                  "duration", "event", "event_date", "included_primary"]
        current_mayo = d.loc[d.cohort.eq("usa")].set_index("key").sort_index()
        frozen_mayo = m.set_index("key").sort_index()
        pd.testing.assert_frame_equal(current_mayo[fields], frozen_mayo[fields])
    m = m[m.included_primary.eq(True)][["key", "strict_event", "strict_duration", "broad_event", "broad_duration"]]
    us = p[p.cohort.eq("usa")].merge(m, on="key", validate="one_to_one")
    verification.check("severe.usa_primary", len(us))

    # Italy: first on-treatment event type
    it = pd.read_excel(MILAN, sheet_name="Foglio1")
    it["patient_id"] = it.ID.astype(str).str.strip().str.lower()
    it = p[p.cohort.eq("italy")].merge(it[["patient_id", "Type of CE on BB"]], on="patient_id", validate="one_to_one")
    verification.check("severe.italy_primary", len(it))
    t = it["Type of CE on BB"].astype(str).str.strip().str.upper()
    it["strict_event"] = (it.event.eq(1) & t.eq("ACA")).astype(int)
    it["broad_event"] = (it.event.eq(1) & t.isin(["ACA", "ICD SHOCK"])).astype(int)
    it["strict_duration"] = it["broad_duration"] = it.duration
    it_types = it.loc[it.event.eq(1), "Type of CE on BB"].str.strip().value_counts().to_dict()

    both = pd.concat([us, it], ignore_index=True)

    def cox(df, ev, dur, cols, strata=None, label=""):
        f = df[[dur, ev] + cols + ([strata] if strata else [])].dropna()
        c = CoxPHFitter().fit(f, dur, ev, strata=[strata] if strata else None)
        s = c.summary.loc["peak_tail"]
        return dict(model=label, n=len(f), events=int(f[ev].sum()), hr=s["exp(coef)"],
                    lo=s["exp(coef) lower 95%"], hi=s["exp(coef) upper 95%"], p=s["p"])

    rows = []
    for ep in ["strict", "broad"]:
        ev, du = f"{ep}_event", f"{ep}_duration"
        rows += [cox(both, ev, du, X, "cohort", f"{ep}: USA+Italy, sex+QTc+current, site strata"),
                 cox(both, ev, du, ["peak_tail"], "cohort", f"{ep}: USA+Italy, current only, site strata"),
                 cox(us, ev, du, X, None, f"{ep}: USA only, sex+QTc+current")]
    rows.append(cox(both, "event", "duration", X, "cohort", "composite (reference): USA+Italy, site strata"))
    res = pd.DataFrame(rows)

    # Channel-current loss by event category (typed sites only)
    cat = np.where(both.broad_event.eq(1), "severe (broad)", np.where(both.event.eq(1), "syncope/other", "no event"))
    desc = (both.assign(category=cat, loss_pct=both.peak_tail * 10)
            .groupby("category").loss_pct.describe()[["count", "mean", "25%", "50%", "75%"]].round(1))

    OUT.mkdir(exist_ok=True)
    res.round(4).to_csv(OUT / "severe_event_models.csv", index=False)
    desc.to_csv(OUT / "loss_by_event_category.csv")
    metadata = dict(date="2026-11-03", status="exploratory; not in manuscript, spec or ledger",
                   italy_first_event_types=it_types,
                   mayo_strict=int(us.strict_event.sum()), mayo_broad=int(us.broad_event.sum()),
                   italy_strict=int(it.strict_event.sum()), italy_broad=int(it.broad_event.sum()),
                   inputs={str((RELEASE / SRC.name).relative_to(ROOT)): sha(SRC),
                           inputs.label(MAYO): sha(MAYO), inputs.label(MILAN): sha(MILAN)},
                   private_configuration_sha256=inputs.private_configuration())
    if args.version == "2.12":
        metadata.update(date="2026-11-19", status="Figure S4", version=args.version)
    (OUT / "summary.json").write_text(json.dumps(metadata, indent=1))
    print(res.round(3).to_string(index=False)); print(desc); print(it_types)


if __name__ == "__main__":
    main()
