"""Summary of the primary model and of the assay comparison on identical patients (used by the assemble stage).

No clinical records or frozen outputs are changed. When source data change, rebuild the documented-treatment windows
first (step 05, pipeline/05_documented_prescription.py).
"""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd
from lifelines import CoxPHFitter
from scipy.stats import chi2

from kcnh2_breakthrough.paths import REPO as ROOT
from kcnh2_breakthrough.config import (
    BOOTSTRAP_DRAWS, COX_PRECISION_PROMOTION_SUMMARY, PROMOTION_CHECK_TOLERANCE, SEED_DISCRIMINATION_BOOTSTRAP
)
INPUT = ROOT / "results/specialist_care_v2.10"
OUTPUT = ROOT / "results/documented_treatment_v2.11/promotion_summary.json"   # the full summary.json is written by the assemble stage
BASE = ["sex_numeric", "qtc_per_10ms"]


def fit(data, predictors):
    """Fit a Cox model of duration and event on the given predictors."""
    return CoxPHFitter().fit(
        data[predictors + ["duration", "event"]], "duration", "event",
        fit_options={"precision": COX_PRECISION_PROMOTION_SUMMARY},
    )


def coefficient(model, term):
    """Hazard ratio, 95% confidence limits and P value of one term."""
    row = model.summary.loc[term]
    return {"hr": float(row["exp(coef)"]),
            "lower": float(row["exp(coef) lower 95%"]),
            "upper": float(row["exp(coef) upper 95%"]), "p": float(row["p"])}


def build(source=INPUT):
    """Summarise the primary model and the assay comparison on identical patients for the release summary
    (ANALYSIS_RULES.md, Primary model, Assay comparison).
    """
    data = pd.read_csv(source / "documented_prescription_patients.csv")
    included = data.included_strict.astype(str).str.lower().eq("true")
    primary = data[included].copy()
    assert data.key.is_unique and data.duration.gt(0).all()
    assert included.equals(data[BASE + ["peak_tail"]].notna().all(axis=1))
    common = primary.dropna(subset=["traff_score"])
    base, full = fit(primary, BASE), fit(primary, BASE + ["peak_tail"])
    current = fit(common, BASE + ["peak_tail"])
    trafficking = fit(common, BASE + ["traff_score"])
    joint = fit(common, BASE + ["peak_tail", "traff_score"])
    lr_current = 2 * (joint.log_likelihood_ - trafficking.log_likelihood_)
    lr_trafficking = 2 * (joint.log_likelihood_ - current.log_likelihood_)
    old = pd.read_csv(source / "model_metrics.csv").set_index("model_id").loc["documented_prescription"]
    assert abs(full.hazard_ratios_["peak_tail"] - old.hr) < 1e-6
    assert abs(full.concordance_index_ - old.c_full) < PROMOTION_CHECK_TOLERANCE
    discrimination = pd.read_csv(source / "discrimination.csv").set_index("model_id").loc["documented_prescription"]
    flow = []
    for site, rows in data.groupby("cohort"):
        complete = rows[rows.included_strict.astype(str).str.lower().eq("true")]
        flow.append(dict(cohort=site, treated_followup=len(rows), events_before_missingness=int(rows.event.sum()),
                         model_patients=len(complete), model_events=int(complete.event.sum()),
                         missing_qtc=int(rows.qtc_per_10ms.isna().sum()),
                         missing_current=int(rows.peak_tail.isna().sum()),
                         missing_sex=int(rows.sex_numeric.isna().sum())))
    sources = [source / name for name in ("documented_prescription_patients.csv", "model_metrics.csv",
                                         "discrimination.csv", "provenance.json")]
    sources.append(Path(__file__))
    return dict(
        spec="2.11", decision_date="2026-10-23", decision="documented beta-blocker therapy",
        treatment_definition="v2.10 documented prescription windows, unchanged",
        flow=flow, treated_followup=len(data), events_before_missingness=int(data.event.sum()),
        primary=dict(patients=len(primary), events=int(primary.event.sum()), variants=int(primary.variant_id.nunique()),
                     **coefficient(full, "peak_tail"), c_base=base.concordance_index_, c_full=full.concordance_index_,
                     optimism_corrected_gain=float(discrimination.gain_corrected),
                     bootstrap_source=f"v2.10, same patients/model; {BOOTSTRAP_DRAWS} variant-cluster draws, seed {SEED_DISCRIMINATION_BOOTSTRAP}"),
        common=dict(patients=len(common), events=int(common.event.sum()),
                    current_only=coefficient(current, "peak_tail"), trafficking_only=coefficient(trafficking, "traff_score"),
                    joint_current=coefficient(joint, "peak_tail"), joint_trafficking=coefficient(joint, "traff_score"),
                    current_beyond_trafficking_lr=float(lr_current), current_beyond_trafficking_p=float(chi2.sf(lr_current, 1)),
                    trafficking_beyond_current_lr=float(lr_trafficking), trafficking_beyond_current_p=float(chi2.sf(lr_trafficking, 1))),
        input_sha256={str(path.relative_to(ROOT) if path.is_relative_to(ROOT) else path):
                      hashlib.sha256(path.read_bytes()).hexdigest() for path in sources},
    )


def main():
    """Write the release 2.11 promotion summary as JSON."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=INPUT)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    args = parser.parse_args()
    result = build(args.source)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: result[key] for key in ("flow", "primary", "common")}, indent=2))


if __name__ == "__main__":
    main()
