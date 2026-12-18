#!/usr/bin/env python3
"""Step 06: the documented-treatment analysis -- documented beta-blocker therapy as the primary analysis.

Reads the documented-prescription patients of release 2.10 and writes every aggregate of the release (models,
proportional-hazards tests, site interaction, flow, descriptive tables, beta-blocker agents, Kaplan-Meier tables,
QTc imputation, bootstraps, summary) to results/documented_treatment_v2.11/ (the release that introduced it). Steps
09a-09i run the same stages on the inputs with the French site response applied (models.site_response_rerun).

Stages (run one at a time; the bootstrap stages can be split into chunks):
  models            Cox models, PH tests, interaction, flow, descriptives, agents
  km                Kaplan-Meier thirds of current loss in treated carriers with measured current
  clinical_example  descriptive on-treatment QTc 440-500 ms comparison
  imputation        QTc multiple imputation on the treated cohort
  bootstrap         common-assay variant-cluster bootstrap (--chunk K --chunks N)
  bootstrap_prior   C-index gain beyond prior events, USA and Italy (--chunk K --chunks N)
  assemble          combine the bootstrap chunks; write discrimination/ and summary.json
Usage: python pipeline/06_documented_treatment.py <stage>
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter, NelsonAalenFitter
from lifelines.statistics import multivariate_logrank_test, proportional_hazard_test
from lifelines.utils import concordance_index
from scipy.stats import chi2, fisher_exact, mannwhitneyu

from kcnh2_breakthrough import inputs
from kcnh2_breakthrough import verification

from kcnh2_breakthrough.rules.events import EVENT_SLOTS
from kcnh2_breakthrough.rules.record_corrections import tables
from kcnh2_breakthrough.paths import REPO as ROOT
from kcnh2_breakthrough.config import (
    BOOTSTRAP_DRAWS, CLINICAL_EXAMPLE_RAW_CUT, COX_PRECISION, IMPUTATIONS, KM_LOGRANK_HORIZONS_YEARS,
    KM_RISK_TABLE_TIMES_YEARS, PERCENT_WT_PER_RAW_UNIT, R_PARITY_RTOL, SEED_DISCRIMINATION_BOOTSTRAP,
    USA_RECENT_QTC_MAX_LAG_DAYS
)
SRC = ROOT / "results/specialist_care_v2.10"
V29 = ROOT / "results/specialist_care_v2.9"
OUT = ROOT / "results/documented_treatment_v2.11"
PATIENTS = SRC / "documented_prescription_patients.csv"
MAYO = inputs.path("mayo_workbook", verify=False)
MILAN = inputs.path("milan_workbook", verify=False)
T, E = "duration", "event"
BASE = ["sex_numeric", "qtc_per_10ms"]
PRIMARY = BASE + ["peak_tail"]
SITES = ["france", "italy", "japan", "usa"]
SEED = SEED_DISCRIMINATION_BOOTSTRAP
AGENTS = ["nadolol", "propranolol", "atenolol", "metoprolol", "bisoprolol", "acebutolol", "nebivolol", "betaxolol",
          "celiprolol", "labetalol", "carvedilol", "carteolol", "sotalol", "pindolol", "timolol"]


def sha(path):
    """SHA-256 of a file."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def agents_in(text):
    """Beta-blocker agents named in a free-text regimen, with three common misspellings read as the intended agent
    (ANALYSIS_RULES.md, Documented beta-blocker therapy).
    """
    s = str(text).lower().replace("propanolol", "propranolol").replace("metorpolol", "metoprolol").replace("naolol", "nadolol")
    return [a for a in AGENTS if a in s]


# ------------------------------------------------------------------ cohort
def load(patients=PATIENTS, version="2.11"):
    """Read the documented-treatment patients of a release and set the types of the flags and model columns."""
    d = pd.read_csv(patients, low_memory=False)
    for c in ["included_strict", "qtc_on_prescription", "included_common", "ever_bb"]:
        d[c] = d[c].astype(str).str.lower().eq("true")
    for c in [T, E, "sex_numeric", "qtc_per_10ms", "peak_tail", "peak_tail_raw", "traff_score", "traff_score_raw",
              "qtc_original_ms", "entry_age", "age_per_10y", "prior_event", "qtc_lag_days", "clinvar_binary",
              "duration_ignore_stops", "event_ignore_stops", "treatment_clock_entry"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    assert d.key.is_unique and (d[T] > 0).all() and d[E].isin([0, 1]).all()
    d["eligible"] = True
    d["included_primary"] = d.included_strict
    assert d.included_primary.equals(d[PRIMARY].notna().all(axis=1))
    d["included_common"] = d.included_primary & d.traff_score.notna()
    counts = (len(d), int(d[E].sum()), int(d.included_primary.sum()), int(d.loc[d.included_primary, E].sum()))
    verification.check({"2.11": "v2_11.treated_counts", "2.12": "v2_12.treated_counts"}[version], counts)
    d = add_agents(d)
    d = add_prior_events(d)
    return d


def add_agents(d):
    """Beta-blocker at the start of the documented course: Mayo from the regimen slot dated at the course start
    (first-listed slot when two share the date), Italy from the Milan workbook 'Type of BB', France and Japan from the
    site field. Names only; doses and adherence were not recorded."""
    usa_dates = tables().USA_DATE_CORRECTIONS
    raw = pd.read_excel(MAYO, sheet_name="Indel and Missense KCNH2")
    raw.columns = raw.columns.str.strip()
    raw = raw.set_index("MAYOID", drop=False)

    def pdate(row, column):
        value = row.get(column)
        key = re.sub(r"[^a-z0-9]+", "_", column.lower()).strip("_")
        fix = usa_dates.get((str(row.MAYOID).strip(), key))
        if fix:
            value = fix[1]
        return pd.to_datetime(value, errors="coerce")

    milan = pd.read_excel(MILAN, sheet_name="Foglio1")
    milan["pid"] = milan.ID.astype(str).str.strip().str.lower()
    milan_bb = dict(zip(milan.pid, milan["Type of BB"]))
    agent, same_day = [], []
    for _, r in d.iterrows():
        if r.cohort == "usa":
            raw_row = raw.loc[r.patient_id]
            cs = pd.Timestamp(r.course_start).normalize()
            names = [str(raw_row.get(f"{s} Treatment (name)")) for s in ("First", "2nd", "3rd", "4th", "5th")
                     if pd.notna(pdate(raw_row, f"{s} Treatment Start Date")) and pdate(raw_row, f"{s} Treatment Start Date").normalize() == cs]
            found = [a for n in names for a in agents_in(n)]
            assert found, r.patient_id
            agent.append(found[0]); same_day.append(len(set(found)) > 1)
        elif r.cohort == "italy":
            found = agents_in(milan_bb[r.patient_id])
            assert len(found) == 1 or (not r.included_primary and len(found) == 0), r.patient_id
            agent.append(found[0] if found else "unnamed beta-blocker"); same_day.append(False)
        else:
            found = agents_in(r.bblocker_name)
            assert len(found) == 1 or (not r.included_primary and len(found) == 0), (r.cohort, r.patient_id)
            agent.append(found[0] if found else "unnamed beta-blocker"); same_day.append(False)
    d["bb_agent_at_start"] = agent
    d["bb_two_agents_same_start_date"] = same_day
    later = []
    for _, r in d.iterrows():
        names = [r.get(c) for c in ("med_2_name", "med_3_name", "med_4_name")]
        later.append(sorted({a for n in names if pd.notna(n) for a in agents_in(n)} - {r.bb_agent_at_start}))
    d["bb_later_agents"] = [";".join(x) for x in later]
    return d


def add_prior_events(d):
    """Cardiac event before beta-blocker therapy (v2.11 definition). Mayo: a dated event on or before the start
    of the documented beta-blocker course (`course_start`; an event on the start day is the indication for treatment).
    The upstream `prior_event` column counts events on or before Mayo entry instead, which for the 122 primary
    patients treated before their first Mayo visit can include on-treatment events; it is kept for provenance only.
    Italy: Milan workbook first cardiac event before the beta-blocker start age, or in the start year when it is not
    the on-treatment event. France and Japan record no pre-treatment history."""
    usa_dates = tables().USA_DATE_CORRECTIONS
    raw = pd.read_excel(MAYO, sheet_name="Indel and Missense KCNH2")
    raw.columns = raw.columns.str.strip()
    raw = raw.set_index("MAYOID", drop=False)

    def pdate(row, column):
        value = row.get(column)
        fix = usa_dates.get((str(row.MAYOID).strip(), re.sub(r"[^a-z0-9]+", "_", column.lower()).strip("_")))
        return pd.to_datetime(fix[1] if fix else value, errors="coerce")

    usa_before, usa_on = {}, {}
    for _, r in d[d.cohort.eq("usa")].iterrows():
        raw_row = raw.loc[r.patient_id]
        cs = pd.Timestamp(r.course_start).normalize()
        dates = [pdate(raw_row, f"{s} Event Date").normalize() for s in EVENT_SLOTS if pd.notna(pdate(raw_row, f"{s} Event Date"))]
        usa_before[r.key], usa_on[r.key] = any(x < cs for x in dates), any(x == cs for x in dates)
    d["prior_event_before_start"] = d.key.map(usa_before)
    d["prior_event_on_start_day"] = d.key.map(usa_on)
    usa_prior = {k: float(usa_before[k] or usa_on[k]) for k in usa_before}
    milan = pd.read_excel(MILAN, sheet_name="Foglio1")
    milan["pid"] = milan.ID.astype(str).str.strip().str.lower()
    ce = pd.to_numeric(milan["Cardiac Event at any time"], errors="coerce").eq(1)
    first = pd.to_numeric(milan["Age at first CE"], errors="coerce")
    bb = pd.to_numeric(milan["Age at BB"], errors="coerce")
    onbb = pd.to_numeric(milan["Age at first CE on BB"], errors="coerce")
    prior = ce & ((first < bb) | ((first == bb) & ~(onbb.notna() & (onbb == first))))
    prior_it = dict(zip(milan.pid, prior.astype(float)))
    d["prior_event_any"] = np.where(d.cohort.eq("usa"), d.key.map(usa_prior),
                                    np.where(d.cohort.eq("italy"), d.patient_id.map(prior_it), np.nan))
    assert d.loc[d.cohort.isin(["usa", "italy"]), "prior_event_any"].notna().all()
    return d


# ------------------------------------------------------------------ fitting helpers
def fit(frame, cov=PRIMARY, strata=None, robust=False, entry=None):
    """Fit a Cox model (Efron ties) on the rows complete for the outcome and terms; return the model, the rows used and
    any fitting warnings (ANALYSIS_RULES.md, Primary model).
    """
    cols = [T, E] + list(cov) + ([strata] if strata else []) + (["variant_id"] if robust else []) + ([entry] if entry else [])
    s = frame.dropna(subset=cols).copy()
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        m = CoxPHFitter().fit(s[cols], T, E, strata=strata, cluster_col="variant_id" if robust else None, robust=robust,
                              entry_col=entry, fit_options={"precision": COX_PRECISION})
    return m, s, " | ".join(str(w.message) for w in captured)


def hr(m, term):
    """Hazard ratio, 95% confidence limits and P value of one term of a fitted model."""
    r = m.summary.loc[term]
    return dict(hr=float(r["exp(coef)"]), lower=float(r["exp(coef) lower 95%"]), upper=float(r["exp(coef) upper 95%"]), p=float(r["p"]))


# ------------------------------------------------------------------ stage: models
def stage_models(d, out=OUT, source=SRC, census_path=V29 / "site_census.csv", version="2.11"):
    """Models stage: primary and sensitivity Cox models, proportional-hazards tests, site interaction, cohort flow,
    descriptive tables and beta-blocker agents (ANALYSIS_RULES.md, Primary model, Proportional hazards,
    Heterogeneity across sites).
    """
    out.mkdir(parents=True, exist_ok=True)
    d.to_csv(out / "combined_analysis.csv", index=False)
    el, main, common = d, d[d.included_primary].copy(), d[d.included_common].copy()
    pt = el[el.peak_tail.notna()].copy()
    models, coefs, fitted = [], [], {}

    def add(mid, frame, cov=PRIMARY, baseline=None, strata=None, robust=False, entry=None, term="peak_tail"):
        m, s, warn = fit(frame, cov, strata, robust, entry)
        # With left truncation the model's time column is age at exit, while
        # person-time and follow-up describe the interval actually observed.
        followup = s[T] - s[entry] if entry and version == "2.12" else s[T]
        r = dict(model_id=mid, n=len(s), events=int(s[E].sum()), variants=int(s.variant_id.nunique()),
                 concordance=m.concordance_index_, log_likelihood=m.log_likelihood_, median_followup=followup.median(),
                 person_years=followup.sum(), covariates=" + ".join(cov), strata=strata or "", variant_robust=robust,
                 entry=entry or "", warnings=warn)
        if baseline is not None:
            b, bs, _ = fit(s, baseline, strata, False, entry)
            assert set(s.index) == set(bs.index)
            lr = max(0.0, 2 * (m.log_likelihood_ - b.log_likelihood_))
            r.update(lr_chi2=lr, lr_df=len(cov) - len(baseline), lr_p=chi2.sf(lr, len(cov) - len(baseline)),
                     baseline_c=b.concordance_index_, delta_c=m.concordance_index_ - b.concordance_index_)
        for name, row in m.summary.iterrows():
            coefs.append(dict(model_id=mid, covariate=name, n=len(s), events=int(s[E].sum()), coefficient=row["coef"],
                              se=row["se(coef)"], hr=row["exp(coef)"], lower=row["exp(coef) lower 95%"],
                              upper=row["exp(coef) upper 95%"], p=row.p))
            if name == term:
                r.update(hr=row["exp(coef)"], lower=row["exp(coef) lower 95%"], upper=row["exp(coef) upper 95%"], p=row.p)
        models.append(r); fitted[mid] = (m, s, cov)
        return m

    add("primary", main, baseline=BASE)
    add("primary_baseline", main, BASE)
    add("primary_variant_robust", main, robust=True)
    add("primary_cohort_stratified", main, baseline=BASE, strata="cohort")
    add("primary_sex_stratified", main, ["qtc_per_10ms", "peak_tail"], baseline=["qtc_per_10ms"], strata="sex_numeric")
    add("primary_age", main, PRIMARY + ["age_per_10y"], baseline=BASE + ["age_per_10y"])
    att = main.copy()
    att["age_exit"] = att.entry_age + att[T]
    att_fit = att.rename(columns={T: "duration_followup"}).rename(columns={"age_exit": T})
    add("primary_attained_age", att_fit, baseline=BASE, strata="cohort", entry="entry_age")
    ign = main.copy()
    ign[T], ign[E] = ign.duration_ignore_stops, ign.event_ignore_stops
    add("primary_ignore_stops", ign, baseline=BASE)
    add("common_baseline", common, BASE)
    add("common_peak_tail", common, PRIMARY, baseline=BASE)
    add("common_traff_score", common, BASE + ["traff_score"], baseline=BASE, term="traff_score")
    add("common_peak_traff_joint", common, PRIMARY + ["traff_score"], baseline=BASE)
    add("common_peak_incremental_to_traff", common, PRIMARY + ["traff_score"], baseline=BASE + ["traff_score"])
    add("common_traff_incremental_to_peak", common, PRIMARY + ["traff_score"], baseline=PRIMARY, term="traff_score")
    add("maximal_traff_score", el, BASE + ["traff_score"], baseline=BASE, term="traff_score")
    classified = main.dropna(subset=["clinvar_binary"])
    add("clinvar_binary_adjusted", classified, PRIMARY + ["clinvar_binary"], baseline=BASE + ["clinvar_binary"])
    add("clinvar_plp_only", main[main.clinvar_binary.eq(1)], baseline=BASE)
    add("clinvar_reference_only", main[main.clinvar_binary.eq(0)], baseline=BASE)
    add("no_qtc_sex_peak_tail", el, ["sex_numeric", "peak_tail"], baseline=["sex_numeric"])
    for c in SITES:
        add("cohort_" + c, main[main.cohort.eq(c)], baseline=BASE)
        add("loco_" + c, main[main.cohort.ne(c)], baseline=BASE)
    add("western", main[main.cohort.ne("japan")], baseline=BASE)
    add("europe", main[main.cohort.isin(["italy", "france"])], baseline=BASE)
    recent = main[main.cohort.ne("usa") | (main.qtc_on_prescription & main.qtc_lag_days.le(USA_RECENT_QTC_MAX_LAG_DAYS))]
    add("mayo_qtc_on_treatment_365days", recent, baseline=BASE)
    add("mayo_qtc_on_treatment_any", main[main.cohort.ne("usa") | main.qtc_on_prescription], baseline=BASE)
    add("mayo_only", main[main.cohort.eq("usa")], baseline=BASE)
    add("mayo_prior_history", main[main.cohort.eq("usa")], PRIMARY + ["prior_event_any"], baseline=BASE + ["prior_event_any"])
    add("italy_prior_history", main[main.cohort.eq("italy")], PRIMARY + ["prior_event_any"], baseline=BASE + ["prior_event_any"])
    mi = main[main.cohort.isin(["usa", "italy"])]
    add("mayo_italy_stratified", mi, baseline=BASE, strata="cohort")
    add("mayo_italy_prior_history", mi, PRIMARY + ["prior_event_any"], baseline=BASE + ["prior_event_any"], strata="cohort")
    # Cross-check this release against independent R fits on its own patients (Efron ties).
    r_models = pd.read_csv(source / "model_metrics.csv").set_index("model_id")
    for mine, theirs in [("primary", "documented_prescription"), ("primary_cohort_stratified", "documented_prescription_stratified"),
                         ("primary_age", "documented_prescription_age"), ("mayo_only", "documented_prescription_mayo"),
                         ("primary_ignore_stops", "documented_prescription_ignore_stops"),
                         ("mayo_qtc_on_treatment_365days", "documented_prescription_recent_on_qtc"),
                         ("primary_attained_age", "documented_prescription_attained_age")]:
        r = next(x for x in models if x["model_id"] == mine)
        assert (r["n"], r["events"]) == (int(r_models.loc[theirs, "patients"]), int(r_models.loc[theirs, "events"])), (mine, r["n"], r["events"])
        assert np.isclose(r["hr"], r_models.loc[theirs, "hr"], rtol=R_PARITY_RTOL), (mine, r["hr"], r_models.loc[theirs, "hr"])
    interaction = []
    for label, s in [("all_four", main), ("western", main[main.cohort.ne("japan")])]:
        s = s.copy()
        dummies = pd.get_dummies(s.cohort, prefix="cohort", drop_first=True, dtype=float)
        s = pd.concat([s, dummies], axis=1)
        products = []
        for c in dummies:
            s[c + "_x_peak_tail"] = s[c] * s.peak_tail
            products.append(c + "_x_peak_tail")
        reduced, _, _ = fit(s, PRIMARY + list(dummies))
        full, _, _ = fit(s, PRIMARY + list(dummies) + products)
        lr = 2 * (full.log_likelihood_ - reduced.log_likelihood_)
        interaction.append(dict(population=label, n=len(s), events=int(s[E].sum()), chi2=lr, df=len(products), p=chi2.sf(lr, len(products))))
    pd.DataFrame(interaction).to_csv(out / "cohort_interaction.csv", index=False)
    pd.DataFrame(models).to_csv(out / "model_metrics.csv", index=False)
    pd.DataFrame(coefs).to_csv(out / "model_coefficients.csv", index=False)
    ph = []
    for label in ["primary", "primary_cohort_stratified", "primary_sex_stratified"]:
        m, s, cov = fitted[label]
        cols = [T, E] + cov + (["cohort"] if label.endswith("cohort_stratified") else ["sex_numeric"] if label.endswith("sex_stratified") else [])
        for transform in ["rank", "km"]:
            test = proportional_hazard_test(m, s[cols], time_transform=transform)
            for term, row in test.summary.iterrows():
                ph.append(dict(model_id=label, transform=transform, covariate=term, chi2=row.test_statistic, p=row.p))
    pd.DataFrame(ph).to_csv(out / "proportional_hazards.csv", index=False)
    # The source registry census is version-specific; the v2.9 flow below is the historical comparator.
    census = pd.read_csv(census_path).set_index("cohort")
    flow = []
    for c in SITES:
        a = d[d.cohort.eq(c)]
        for stage, s in [("in_scope_missense", None), ("treated_followup", a), ("clinical_complete", a[a[BASE].notna().all(axis=1)]),
                         ("peak_tail_available", a[a.peak_tail.notna()]), ("primary", a[a.included_primary]), ("common", a[a.included_common])]:
            flow.append(dict(cohort=c, stage=stage, n=int(census.loc[c, "carriers"]) if s is None else len(s),
                             events=np.nan if s is None else int(s[E].sum())))
    pd.DataFrame(flow).to_csv(out / "cohort_flow.csv", index=False)
    v29flow = pd.read_csv(V29 / "cohort_flow.csv")
    left = []
    for c in SITES:   # treated follow-up versus the v2.9 specialist-care eligibility, for the flow legend
        e29 = int(v29flow[(v29flow.cohort == c) & (v29flow.stage == "eligible")].n.iloc[0])
        left.append(dict(cohort=c, in_scope=int(census.loc[c, "carriers"]), v29_eligible=e29, treated_followup=int((d.cohort == c).sum()),
                         removed_from_v29=e29 - int((d.cohort == c).sum())))
    pd.DataFrame(left).to_csv(out / "treated_vs_v29_eligibility.csv", index=False)

    def descriptive(frame, population, grouping):
        rows = []
        for group, s in [("all", frame)] + list(frame.groupby(grouping, dropna=False)):
            rows.append(dict(population=population, group=str(group), variable="carriers", n=len(s), value=len(s)))
            rows.append(dict(population=population, group=str(group), variable="events", n=len(s), value=int(s[E].sum())))
            for c in ["entry_age", "qtc_original_ms", "sex_numeric", T, "peak_tail_raw", "traff_score_raw"]:
                x = pd.to_numeric(s[c], errors="coerce").dropna()
                rows.append(dict(population=population, group=str(group), variable=c, n=len(x), missing=len(s) - len(x),
                                 mean=x.mean(), sd=x.std(), median=x.median(), q1=x.quantile(.25), q3=x.quantile(.75),
                                 sum=x.sum() if c == "sex_numeric" else np.nan))
        return rows

    pd.DataFrame(descriptive(el, "treated", "cohort") + descriptive(main, "primary", "cohort")).to_csv(out / "table1_by_cohort.csv", index=False)
    pd.DataFrame(descriptive(main, "primary", E)).to_csv(out / "table2_by_event.csv", index=False)
    pv = []
    for c in ["sex_numeric", "qtc_original_ms", "peak_tail_raw", "traff_score_raw", "entry_age", T]:
        a = pd.to_numeric(main.loc[main[E].eq(0), c], errors="coerce").dropna()
        b = pd.to_numeric(main.loc[main[E].eq(1), c], errors="coerce").dropna()
        if c == "sex_numeric":
            value, method = fisher_exact([[int(a.sum()), len(a) - int(a.sum())], [int(b.sum()), len(b) - int(b.sum())]]).pvalue, "two-sided Fisher exact"
        else:
            value, method = mannwhitneyu(a, b, alternative="two-sided").pvalue, "two-sided Mann-Whitney U"
        pv.append(dict(variable=c, n_nonevent=len(a), n_event=len(b), method=method, p=value))
    pd.DataFrame(pv).to_csv(out / "table2_pvalues.csv", index=False)
    comp = el.copy()
    comp["model_inclusion"] = np.where(comp.included_primary, "included", "excluded_missing_primary_covariates")
    pd.DataFrame(descriptive(comp, "treated", "model_inclusion")).to_csv(out / "included_excluded_comparison.csv", index=False)
    main.groupby(["cohort", "clinvar_analysis_group"]).agg(n=(E, "size"), events=(E, "sum")).reset_index().to_csv(out / "clinvar_coverage.csv", index=False)
    ag = []
    for pop, s in [("primary", main), ("treated", el)]:
        for c in SITES + ["all"]:
            g = s if c == "all" else s[s.cohort.eq(c)]
            for a, n in g.bb_agent_at_start.value_counts().items():
                ag.append(dict(population=pop, cohort=c, agent=a, n=int(n)))
    pd.DataFrame(ag).to_csv(out / "beta_blocker_agents.csv", index=False)
    later = main[main.bb_later_agents.ne("")]
    usa = main[main.cohort.eq("usa")]
    usa_lag = (pd.to_datetime(usa.qtc_date) - pd.to_datetime(usa.course_start)).dt.days
    assert usa_lag.notna().all() and (usa.qtc_on_prescription == (usa_lag > 0)).all()
    json.dump(dict(primary_two_agents_same_start_date=int(main.bb_two_agents_same_start_date.sum()),
                   primary_patients_with_later_recorded_agent=len(later),
                   later_agents_primary=sorted({a for x in later.bb_later_agents for a in x.split(";")}),
                   prior_event_available=dict(usa=int(main.cohort.eq("usa").sum()), italy=int(main.cohort.eq("italy").sum())),
                   prior_event_counts=dict(usa=int(main.loc[main.cohort.eq("usa"), "prior_event_any"].sum()),
                                           italy=int(main.loc[main.cohort.eq("italy"), "prior_event_any"].sum())),
                   mayo_prior_event_split=dict(before_treatment_start=int(usa.prior_event_before_start.eq(True).sum()),
                                               on_start_day_only=int((usa.prior_event_on_start_day.eq(True) & ~usa.prior_event_before_start.eq(True)).sum()),
                                               on_or_before_mayo_entry_superseded=int(usa.prior_event.sum())),
                   mayo_qtc_timing=dict(before_treatment_start=int((usa_lag < 0).sum()), on_start_day=int((usa_lag == 0).sum()),
                                        after_treatment_start=int((usa_lag > 0).sum())),
                   mayo_entry_after_treatment_start=int((pd.to_datetime(usa.entry) > pd.to_datetime(usa.course_start)).sum()),
                   mayo_qtc_on_prescription=int(main.loc[main.cohort.eq("usa"), "qtc_on_prescription"].sum()),
                   mayo_qtc_pretreatment=int((~main.loc[main.cohort.eq("usa"), "qtc_on_prescription"]).sum())),
              open(out / "cohort_facts.json", "w"), indent=2)
    print(pd.DataFrame(models)[["model_id", "n", "events", "hr", "lower", "upper", "p"]].round(4).to_string(index=False))
    print(pd.DataFrame(interaction).round(4).to_string(index=False))


# ------------------------------------------------------------------ stage: km
def stage_km(d, out=OUT):
    """Thirds of channel-function loss in two populations: every treated carrier with measured current (grouping
    "tertile", 542; Figure S2) and the primary analysis cohort (grouping "tertile_primary", 440; Figure 1).
    Log-rank tests at 15 years (the figures' horizon) and 20 years."""
    risk, survival, groups, logs, summary, carriers = [], [], [], [], {}, None
    for grouping, km in [("tertile", d[d.peak_tail.notna()].copy()), ("tertile_primary", d[d.included_primary].copy())]:
        km["dysfunction_pct"] = (km.peak_tail_raw * PERCENT_WT_PER_RAW_UNIT).clip(0, 100)
        km["tertile"], bins = pd.qcut(km.dysfunction_pct, 3, labels=["Low", "Middle", "High"], retbins=True)
        if grouping == "tertile":
            carriers = km[["cohort", "patient_id", "key", T, E, "dysfunction_pct", "tertile"]].copy()
        else:
            carriers["tertile_primary"] = carriers.key.map(dict(zip(km.key, km.tertile.astype(str))))
        for horizon in KM_LOGRANK_HORIZONS_YEARS:
            durations, events = km[T].clip(upper=horizon), km[E] * km[T].le(horizon)
            lr = multivariate_logrank_test(durations, km.tertile, events)
            logs.append(dict(grouping=grouping, horizon=horizon, n=len(km), events=int(km[E].sum()), events_to_horizon=int(events.sum()),
                             logrank_chi2=lr.test_statistic, logrank_p=lr.p_value))
        for group, s in km.groupby("tertile", observed=True):
            obs = s[E] * s[T].le(KM_LOGRANK_HORIZONS_YEARS[-1])
            m = KaplanMeierFitter().fit(s[T].clip(upper=KM_LOGRANK_HORIZONS_YEARS[-1]), obs)
            groups.append(dict(grouping=grouping, group=str(group), n=len(s), events=int(s[E].sum()), events_to20=int(obs.sum()),
                               min_pct=s.dysfunction_pct.min(), max_pct=s.dysfunction_pct.max()))
            for t in KM_RISK_TABLE_TIMES_YEARS:
                risk.append(dict(grouping=grouping, group=str(group), year=t, at_risk=int(s[T].ge(t).sum()), survival=float(m.predict(t))))
            for t, v in m.survival_function_.iloc[:, 0].items():
                ci = m.confidence_interval_.loc[t]
                survival.append(dict(grouping=grouping, group=str(group), year=t, survival=v, lower=ci.iloc[0], upper=ci.iloc[1]))
        summary[grouping] = dict(n=len(km), events=int(km[E].sum()), tertile_cutpoints_percent=bins.tolist())
    carriers.to_csv(out / "km_carriers.csv", index=False)
    pd.DataFrame(risk).to_csv(out / "km_risk_table.csv", index=False)
    pd.DataFrame(survival).to_csv(out / "km_survival.csv", index=False)
    pd.DataFrame(groups).to_csv(out / "km_groups.csv", index=False)
    pd.DataFrame(logs).to_csv(out / "km_logrank.csv", index=False)
    json.dump(dict(**summary["tertile"], primary=summary["tertile_primary"]), open(out / "km_summary.json", "w"), indent=2)
    print(pd.DataFrame(groups).to_string(index=False))
    print(pd.DataFrame(logs).round(6).to_string(index=False))


def clinical_example_band(d):
    """v2.11 descriptive addendum 1: original July QTc band and 30%-WT cutoff.

    Use measured on-treatment QTc only. For Mayo, the existing prescription flag
    requires the selected entry ECG to be strictly after the course start. Other
    sites supply an on-beta-blocker QTc without an ECG date. No later ECG is
    substituted and follow-up is not shifted. This is not a matched comparison.
    """
    primary = d.included_primary.astype(str).str.lower().eq("true")
    on_treatment = d.cohort.ne("usa") | d.qtc_on_prescription.astype(str).str.lower().eq("true")
    return d[primary & on_treatment & d.qtc_original_ms.between(440, 500)].copy()


def stage_clinical_example(d, out=OUT, patients=PATIENTS, version="2.11"):
    """Descriptive 1-KM at 10 years with pointwise log-log Greenwood intervals.

    The old example called >30% WT 'preserved'; use the numerical labels instead.
    Cutoffs are retained from the July example, not optimized on these outcomes.
    No hypothesis test or individual treatment threshold is inferred.
    """
    band = clinical_example_band(d)
    rows = []
    for label, mask in [("current_gt30pct_WT", band.peak_tail_raw.lt(CLINICAL_EXAMPLE_RAW_CUT)),
                        ("current_le30pct_WT", band.peak_tail_raw.ge(CLINICAL_EXAMPLE_RAW_CUT))]:
        g = band[mask]
        if g.empty or not g[T].ge(10).any():
            raise ValueError(f"No observed support at 10 years for {label}")
        km = KaplanMeierFitter().fit(g[T], g[E])
        ci = km.confidence_interval_.loc[lambda x: x.index <= 10].iloc[-1]
        row = dict(spec_version=f"v{version}_descriptive_addendum_1", group=label,
                   qtc_lower_ms=440, qtc_upper_ms=500, current_cutoff_pct_wt=30,
                   horizon_years=10, n=len(g), variants=g.variant_id.nunique(),
                   events=int(g[E].sum()), events_to10=int((g[E] * g[T].le(10)).sum()),
                   mean_qtc_ms=g.qtc_original_ms.mean(), median_qtc_ms=g.qtc_original_ms.median(),
                   male_n=int(g.sex_numeric.sum()), median_followup_years=g[T].median(),
                   at_risk5=int(g[T].ge(5).sum()), at_risk10=int(g[T].ge(10).sum()),
                   risk10=1 - float(km.predict(10)),
                   risk10_ci_low=1 - float(ci.iloc[1]), risk10_ci_high=1 - float(ci.iloc[0]),
                   ci_method="pointwise log-log Greenwood, not variant-cluster bootstrap",
                   input_sha256=sha(patients))
        for site in SITES:
            sg = g[g.cohort.eq(site)]
            row[f"{site}_n"] = len(sg)
            row[f"{site}_events"] = int(sg[E].sum())
        rows.append(row)
    result = pd.DataFrame(rows)
    result.to_csv(out / "clinical_example.csv", index=False)
    print(result[["group", "n", "events", "mean_qtc_ms", "risk10", "risk10_ci_low",
                  "risk10_ci_high", "at_risk10"]].to_string(index=False))


def parse(stage):
    """Command-line options of the release 2.11 stages."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage", choices=["models", "km", "clinical_example", "imputation", "bootstrap", "bootstrap_prior", "assemble"])
    ap.add_argument("--chunk", type=int, default=0)
    ap.add_argument("--chunks", type=int, default=1)
    ap.add_argument("--draws", type=int, default=BOOTSTRAP_DRAWS)
    ap.add_argument("--m", type=int, default=IMPUTATIONS)
    return ap.parse_args(stage)


def run_stage(stage, *, source, census, out, version="2.12", chunk=0, chunks=1, draws=BOOTSTRAP_DRAWS, m=IMPUTATIONS):
    """Run one results stage against the version's prescription cohort, independent R fits and registry census."""
    source, census, out = Path(source), Path(census), Path(out)
    if source.resolve() == out.resolve():
        raise ValueError("Separate the upstream R fits from the downstream Python results")
    if version == "2.12" and (source.resolve() == SRC.resolve() or out.resolve() == OUT.resolve()):
        raise ValueError("v2.12 requires corrected source inputs and a separate results directory")
    patients = source / "documented_prescription_patients.csv"
    data = load(patients, version)
    if stage == "models":
        stage_models(data, out=out, source=source, census_path=census, version=version)
    elif stage == "km":
        stage_km(data, out=out)
    elif stage == "clinical_example":
        stage_clinical_example(data, out=out, patients=patients, version=version)
    else:
        from kcnh2_breakthrough.models import documented_treatment_resampling as extra

        if stage == "imputation":
            extra.stage_imputation(data, m, out=out)
        elif stage in ("bootstrap", "bootstrap_prior"):
            if chunks < 1 or not 0 <= chunk < chunks or draws < chunks:
                raise ValueError("Require 0 <= chunk < chunks <= draws")
            fn = extra.stage_bootstrap if stage == "bootstrap" else extra.stage_bootstrap_prior
            fn(data, chunk, chunks, draws, out=out)
        elif stage == "assemble":
            extra.stage_assemble(data, out=out, source=source, version=version)
        else:
            raise ValueError(f"Unknown results stage: {stage}")


def main():
    """Run one release 2.11 stage on the release 2.10 prescription cohort."""
    a = parse(sys.argv[1:])
    warnings.filterwarnings("ignore", category=FutureWarning)
    run_stage(a.stage, source=SRC, census=V29 / "site_census.csv", out=OUT, version="2.11",
              chunk=a.chunk, chunks=a.chunks, draws=a.draws, m=a.m)


if __name__ == "__main__":
    main()
