#!/usr/bin/env python3
"""Step 04: first-visit cohort -- the analysis set before documented therapy was required, and its models.

USA patients are followed from the first Mayo Clinic specialist visit to the last visit whatever the treatment
(`rules/first_visit_follow_up.py`); France, Italy and Japan from the beta-blocker start, taken as the start of care
at the site, with follow-up censored at a documented stop (the treatment cohort of step 02, merged with the variant
features in step 03). The genetic scope, the additional-variant exclusions and the ClinVar groups are the rules in
force. Earlier rule kept here: USA follow-up is not restricted to documented therapy; the documented-treatment windows
(step 05) replace it. `build_inputs(site_response_applied=True)` gives the same cohort with the French site's answers
applied, which the later releases start from. Outputs go to results/specialist_care_v2.9/ (the release that
introduced this cohort).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test, proportional_hazard_test
from scipy.stats import chi2, mannwhitneyu, fisher_exact

from kcnh2_breakthrough.paths import REPO as ROOT
from kcnh2_breakthrough.config import COX_PRECISION, QTC_UNIT_MS, USA_RECENT_QTC_MAX_LAG_DAYS
from kcnh2_breakthrough import inputs
from kcnh2_breakthrough.dataset import registry
from kcnh2_breakthrough.ingest.clinvar import SNAPSHOT, annotate_frame, load_index, normalize_cdna, normalize_protein
from kcnh2_breakthrough.rules import qtc as qtc_rules
from kcnh2_breakthrough.rules.exposure import loss_percent, per_model_unit
from kcnh2_breakthrough.rules.first_visit_follow_up import first_visit_rows
from kcnh2_breakthrough.rules.record_corrections import tables
from kcnh2_breakthrough.rules.site_response import correct_longitudinal
from kcnh2_breakthrough.rules.sites import BASE_TERMS as BASE, FEATURE_TERMS as FEATURE, PRIMARY_TERMS as PRIMARY
from kcnh2_breakthrough.rules.time_zero import years
from kcnh2_breakthrough.rules.variant_labels import assay_key_corrections, canonical_label, peak_tail_table

RAW = inputs.path("mayo_workbook", verify=False)
META = ROOT / "data/processed/kcnh2_all_cohorts_combined_20261006_v2.2_ontx_qtc_onbb.csv"
FEATURES = ROOT / "data/raw/features/merged_covariates.csv"
CURRENT = inputs.path("survival_merged", verify=False)
RELEASE = "2.9"   # release that introduced this cohort; names its output folder and summary
OUT = ROOT / "results/specialist_care_v2.9"
OTHER_WINDOW = "beta-blocker start, taken as initiation of care at the site (assumed; site to confirm)"
DEFINITION = ("v2.4 windows; all sites retain missense variants only (start-loss and all in-frame variants excluded); "
              "exclude documented explanatory additional variants; Mayo: an event on the "
              "beta-blocker start day is the indication, not an outcome; records whose protein change and cDNA disagree "
              "are left out until the site resolves them; P/LP=1, others=0")
T, E = "duration", "event"


def build_inputs(*, site_response_applied: bool = False):
    """First-visit cohort with the genetic scope, ClinVar groups and variant features; returns (cohort, reference),
    where the reference is the step-03 treatment cohort of the other sites restricted to the registry in scope
    (ANALYSIS_RULES.md, Eligible variants, ClinVar classification).
    """
    usa_exclusions = tables().USA_SECOND_VARIANT_OR_KCNQ1
    raw = pd.read_excel(RAW, sheet_name="Indel and Missense KCNH2")
    meta = pd.read_csv(META, low_memory=False)
    meta = meta[meta.cohort.eq("usa")]
    starts = pd.to_datetime(meta.v2_bb_start_date, errors="coerce")
    first_starts = {str(p).strip(): d for p, d in zip(meta.patient_id, starts) if pd.notna(d)}
    mayo = first_visit_rows(raw, usa_exclusions, first_starts)
    keep = [c for c in meta if c not in mayo and c not in ["qtc", "qtc_onbb"]]
    mayo = mayo.merge(meta[["patient_id"] + keep], on="patient_id", validate="one_to_one")
    feat_source = pd.read_csv(FEATURES)
    feat = feat_source.copy()
    feat["key"] = feat["var"].astype(str).str.upper().str.strip()
    feat = feat.drop_duplicates("key", keep="first").set_index("key")
    mayo["variant_id"] = mayo.variant_id.map(canonical_label)
    corrected_peak = peak_tail_table(feat_source)
    key = mayo.variant_id.str.upper().str.strip()
    for name in FEATURE:
        mayo[name + "_raw"] = key.map(corrected_peak if name == "peak_tail" else feat[name])
        mayo[name] = per_model_unit(name, mayo[name + "_raw"])
    mayo["qtc"] = mayo.qtc_per_10ms * QTC_UNIT_MS
    mayo["qtc_original_ms"] = mayo.qtc_baseline
    mayo["qtc_was_winsorized"] = mayo.qtc_baseline.ne(mayo.qtc) & mayo.qtc_baseline.notna()
    mayo["window_basis"] = "documented first Mayo specialist visit; any treatment"
    mayo["clinic_entry_verified"] = True
    mayo["qt_measurement_basis"] = "latest dated ECG on or before Mayo entry"
    mayo["eligible"] = mayo.exclusion.eq("") & mayo.duration.gt(0)
    dob = pd.to_datetime(raw.set_index("MAYOID")["Date of birth"], errors="coerce")
    mayo["entry_age"] = years((mayo.first_mayo_date - mayo.patient_id.map(dob)).dt.days)
    current = pd.read_csv(CURRENT, low_memory=False)
    if site_response_applied:
        current = correct_longitudinal(current, feat, corrected_peak)
    # Carriers excluded from the USA cohort also leave the reference cohort.
    current = current[~(current.cohort.eq("usa") & current.patient_id.isin(list(usa_exclusions)))]
    other = current[current.cohort.ne("usa")].copy()
    other[T] = other.duration_bblock_to_event_censoring
    other[E] = other.had_event_on_bblockers
    other["eligible"] = other[T].gt(0) & other[E].notna()
    other["exclusion"] = other.v2_exclusion_reason.fillna("")
    other["window_basis"] = OTHER_WINDOW
    other["clinic_entry_verified"] = False
    other["qt_measurement_basis"] = "v2.2 on-beta-blocker QTc; measurement date unavailable"
    other["entry_age"] = other.bblocker_age_started
    other["ever_bb"] = True
    other["variant_id"] = other.variant_id.map(canonical_label)
    k = other.variant_id.astype(str).str.upper().str.strip()
    fix = k.isin(set(assay_key_corrections()) | set(assay_key_corrections().values()))
    other.loc[fix, "peak_tail_raw"] = k[fix].map(corrected_peak)
    other.loc[fix, "peak_tail"] = per_model_unit("peak_tail", other.loc[fix, "peak_tail_raw"])
    combined = pd.concat([other, mayo], ignore_index=True)
    combined["eligible_before_scope"] = combined.eligible.copy()   # for the add-back sensitivity models
    combined, inventory = registry.merge_scope(combined, site_response_applied=site_response_applied)
    combined = annotate_frame(combined)
    if site_response_applied:
        unresolved = combined.bichat_identity_status.eq("unresolved")
        combined.loc[unresolved, ["clinvar_analysis_group", "clinvar_match_basis"]] = [
            "Unresolved source identity", "Bichat response: cDNA/protein disagreement"]
        confirmed = combined[combined.bichat_identity_status.eq("confirmed")].set_index("patient_id")
        revised = current.cohort.eq("france") & current.patient_id.isin(confirmed.index)
        for field in ["clinvar", "clinvar.description"]:
            current.loc[revised, field] = current.loc[revised, "patient_id"].map(confirmed[field])
    allowed = set(map(tuple, inventory.loc[inventory.in_scope, ["cohort", "patient_id"]].to_numpy()))
    current = current[[tuple(x) in allowed for x in current[["cohort", "patient_id"]].to_numpy()]].copy()
    # Columns under the names of the treatment cohort, restricted to the followed patients (USA: any treatment).
    combined["duration_bblock_to_event_censoring"] = combined[T].where(combined.eligible)
    combined["had_event_on_bblockers"] = combined[E].where(combined.eligible)
    combined["age_at_analysis_entry"] = combined["entry_age"]
    combined["included_primary"] = combined.eligible & combined[PRIMARY].notna().all(axis=1)
    combined["included_common"] = combined.eligible & combined[BASE + FEATURE[:2]].notna().all(axis=1)
    if combined[["cohort", "patient_id"]].duplicated().any():
        raise ValueError("Duplicate cohort/patient keys")
    return combined, current


def fit(frame, covariates=PRIMARY, strata=None, robust=False):
    """Fit a Cox model (Efron ties) on rows complete for the outcome and terms with positive follow-up; return the
    model, the rows used and any warnings.
    """
    columns = [T, E] + covariates + (["cohort"] if strata else []) + (["variant_id"] if robust else [])
    s = frame.dropna(subset=columns).copy()
    s = s[s[T].gt(0)]
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        model = CoxPHFitter().fit(s[columns], T, E, strata="cohort" if strata else None,
            cluster_col="variant_id" if robust else None, robust=robust,
            fit_options={"precision": COX_PRECISION})
    return model, s, " | ".join(str(w.message) for w in captured)


def run(out=None):
    """Build the first-visit cohort and write its registry inventory, models, flow, Kaplan-Meier tables and summary."""
    OUT = Path(out) if out is not None else globals()["OUT"]
    OUT.mkdir(parents=True, exist_ok=True)
    df, reference = build_inputs()
    df.to_csv(OUT / "combined_analysis.csv", index=False)
    inventory = registry.registry_inventory(df, site_response_applied=False)
    inventory.to_csv(OUT / "source_eligibility.csv", index=False)
    registry.census(inventory, df).to_csv(OUT / "site_census.csv", index=False)
    annotation_cols = ["variant_id"] + [c for c in df if c.startswith("clinvar_")]
    df[annotation_cols].drop_duplicates().to_csv(OUT / "clinvar_annotations.csv", index=False)
    df[df.included_primary].groupby(["cohort", "clinvar_analysis_group"]).agg(
        n=("event", "size"), events=("event", "sum")).reset_index().to_csv(OUT / "clinvar_coverage.csv", index=False)
    el = df[df.eligible].copy()
    main = df[df.included_primary].copy()
    common = df[df.included_common].copy()
    models, coefficients, fitted = [], [], {}

    def add(model_id, frame, cov=PRIMARY, baseline=None, strata=False, robust=False):
        m, s, warn = fit(frame, cov, strata, robust)
        r = dict(model_id=model_id, n=len(s), events=int(s[E].sum()), variants=s.variant_id.nunique(),
                 concordance=m.concordance_index_, log_likelihood=m.log_likelihood_, aic=m.AIC_partial_,
                 median_followup=s[T].median(), person_years=s[T].sum(), covariates=" + ".join(cov),
                 warnings=warn, stratified=strata, variant_robust=robust)
        if baseline:
            b, bs, _ = fit(s, baseline, strata)
            assert set(s.index) == set(bs.index)
            lr = max(0., 2 * (m.log_likelihood_ - b.log_likelihood_))
            r.update(delta_aic=m.AIC_partial_ - b.AIC_partial_, lr_chi2=lr,
                     lr_df=len(cov)-len(baseline), lr_p=chi2.sf(lr, len(cov)-len(baseline)),
                     baseline_c=b.concordance_index_, delta_c=m.concordance_index_-b.concordance_index_)
        for name, row in m.summary.iterrows():
            item = dict(model_id=model_id, covariate=name, n=len(s), events=int(s[E].sum()),
                        coefficient=row["coef"], se=row["se(coef)"], hr=row["exp(coef)"],
                        lower=row["exp(coef) lower 95%"], upper=row["exp(coef) upper 95%"], p=row.p)
            coefficients.append(item)
            if name == "peak_tail":
                r.update({k:item[k] for k in ["hr", "lower", "upper", "p"]})
        models.append(r)
        fitted[model_id] = (m, s, cov)
        return m

    add("primary", main, baseline=BASE)
    add("primary_baseline", main, BASE)
    add("primary_variant_robust", main, robust=True)
    add("primary_cohort_stratified", main, strata=True, baseline=BASE)
    add("common_baseline", common, BASE)
    for f in FEATURE[:2]:
        add("common_" + f, common, BASE + [f], baseline=BASE)
        add("maximal_" + f, el, BASE + [f], baseline=BASE)
    add("common_peak_traff_joint", common, BASE + FEATURE[:2], baseline=BASE)
    add("common_peak_incremental_to_traff", common, BASE + FEATURE[:2], baseline=BASE + ["traff_score"])
    add("common_traff_incremental_to_peak", common, BASE + FEATURE[:2], baseline=BASE + ["peak_tail"])
    classified = main.dropna(subset=["clinvar_binary"])
    add("clinvar_binary_adjusted", classified, PRIMARY + ["clinvar_binary"], baseline=BASE + ["clinvar_binary"])
    add("clinvar_plp_only", main[main.clinvar_binary.eq(1)], baseline=BASE)
    add("clinvar_reference_only", main[main.clinvar_binary.eq(0)], baseline=BASE)
    # Unresolved-identity carriers are out of the primary. Sensitivity models add them back under each label: as
    # supplied, and as the protein their DNA change encodes.
    identity_swaps = 0
    _, _, by_cdna = load_index()
    back = df[df.identity_unresolved.eq(True) & df.eligible_before_scope.eq(True) & df[PRIMARY].notna().all(axis=1)]
    assert len(back) == len(tables().FRANCE_IDENTITY_UNRESOLVED), "unresolved-identity carriers differ from the registry"
    with_back = pd.concat([main, back])
    add("with_unresolved_as_protein", with_back, baseline=BASE)
    as_cdna = with_back.copy()
    peak = peak_tail_table(pd.read_csv(FEATURES))
    for i, r in back.iterrows():
        cdna = next((normalize_cdna(r[c], allow_bare=True) for c in ["nucleotide_rev", "nucleotide_orig"]
                     if c in r and pd.notna(r[c]) and normalize_cdna(r[c], allow_bare=True)), "")
        proteins = {normalize_protein(m[1]) for x in by_cdna.get(cdna, []) if (m := re.search(r"\(p\.([^()]*)\)", x["title"]))}
        assert len(proteins) == 1, proteins
        as_cdna.loc[i, "peak_tail"] = per_model_unit("peak_tail", peak.get(next(iter(proteins))))
        identity_swaps += 1
    add("with_unresolved_as_cdna", as_cdna, baseline=BASE)
    add("no_qtc_sex_peak_tail", el, ["sex_numeric", "peak_tail"], baseline=["sex_numeric"])
    for cohort in sorted(el.cohort.unique()):
        add("cohort_" + cohort, main[main.cohort.eq(cohort)], baseline=BASE)
        add("loco_" + cohort, main[main.cohort.ne(cohort)], baseline=BASE)
    add("western", main[main.cohort.ne("japan")], baseline=BASE)
    add("europe", main[main.cohort.isin(["italy", "france"])], baseline=BASE)
    # Relatives with a KCNQ1 variant of uncertain significance stay in the primary; sensitivity without them.
    add("primary_without_kcnq1_vus_relatives", main[~(main.cohort.eq("usa") & main.patient_id.isin(tables().MAYO_KCNQ1_VUS_RELATIVES))],
        baseline=BASE)
    reference[T], reference[E] = reference.duration_bblock_to_event_censoring, reference.had_event_on_bblockers
    add("reference_v2_2_bb", reference, baseline=BASE)
    for label, allowed in [("mayo_ever_bb", el.ever_bb.eq(True)),
                           ("mayo_qtc_365days", el.qtc_lag_days.le(USA_RECENT_QTC_MAX_LAG_DAYS)),
                           ("mayo_qtc_90days", el.qtc_lag_days.le(90))]:
        add(label, el[el.cohort.ne("usa") | allowed], baseline=BASE)
        add(label + "_usa", el[el.cohort.eq("usa") & allowed], baseline=BASE)
    all_qtc = el.copy()
    other = all_qtc.cohort.ne("usa")
    all_qtc.loc[other, "qtc_per_10ms"] = qtc_rules.per_10ms(all_qtc.loc[other, "qtc_all"])
    add("alternative_all_known_qtc", all_qtc, baseline=BASE)
    add("mayo_prior_history", el[el.cohort.eq("usa")], PRIMARY + ["prior_event"], baseline=BASE + ["prior_event"])
    # Match participants in comparison models; never compare likelihoods across cohorts.
    interaction = []
    for label, s in [("all_four", main), ("western", main[main.cohort.ne("japan")])]:
        s = s.copy()
        dummies = pd.get_dummies(s.cohort, prefix="cohort", drop_first=True, dtype=float)
        s = pd.concat([s, dummies], axis=1)
        products = []
        for c in dummies:
            name = c + "_x_peak_tail"
            s[name] = s[c] * s.peak_tail
            products.append(name)
        reduced, _, _ = fit(s, PRIMARY + list(dummies))
        full, _, _ = fit(s, PRIMARY + list(dummies) + products)
        lr = 2*(full.log_likelihood_-reduced.log_likelihood_)
        interaction.append(dict(population=label, n=len(s), events=int(s.event.sum()),
                                chi2=lr, df=len(products), p=chi2.sf(lr, len(products))))
    pd.DataFrame(interaction).to_csv(OUT / "cohort_interaction.csv", index=False)
    pd.DataFrame(models).to_csv(OUT / "model_metrics.csv", index=False)
    pd.DataFrame(coefficients).to_csv(OUT / "model_coefficients.csv", index=False)

    ph = []
    for label in ["primary", "primary_cohort_stratified"]:
        m, s, cov = fitted[label]
        cols = [T, E] + cov + (["cohort"] if label.endswith("stratified") else [])
        for transform in ["rank", "km"]:
            test = proportional_hazard_test(m, s[cols], time_transform=transform)
            for term, row in test.summary.iterrows():
                ph.append(dict(model_id=label, transform=transform, covariate=term,
                               chi2=row.test_statistic, p=row.p))
    pd.DataFrame(ph).to_csv(OUT / "proportional_hazards.csv", index=False)
    raw_counts = {"usa":275, "italy":164, "japan":588, "france":78}
    flow = []
    for cohort, source_n in raw_counts.items():
        a = df[df.cohort.eq(cohort)]
        a = a[a.in_scope]
        source_n = len(inventory[inventory.cohort.eq(cohort) & inventory.returned & inventory.in_scope])
        for stage, s in [("source", None), ("unique_kcnh2_source", None), ("harmonized_rows", a), ("eligible", a[a.eligible]),
                         ("clinical_complete", a[a.eligible & a[BASE].notna().all(axis=1)]),
                         ("peak_tail_available", a[a.eligible & a.peak_tail.notna()]),
                         ("primary", a[a.included_primary]), ("common", a[a.included_common])]:
            flow.append(dict(cohort=cohort, stage=stage, n=source_n if s is None else len(s),
                             events=np.nan if s is None else int(s.loc[s.eligible,E].sum()),
                             clinic_entry_verified=cohort == "usa"))
    pd.DataFrame(flow).to_csv(OUT / "cohort_flow.csv", index=False)
    exclusions = df[~df.eligible].groupby(["cohort", "exclusion"], dropna=False).size().reset_index(name="n")
    exclusions.to_csv(OUT / "exclusions.csv", index=False)

    def descriptive(frame, population, grouping):
        rows = []
        for group, s in [("all", frame)] + list(frame.groupby(grouping, dropna=False)):
            rows.append(dict(population=population, group=str(group), variable="carriers", n=len(s), value=len(s)))
            rows.append(dict(population=population, group=str(group), variable="events", n=len(s), value=int(s[E].sum())))
            for c in ["entry_age", "qtc", "sex_numeric", T, "peak_tail_raw", "traff_score_raw", "LQT2_penetrance_adj_raw"]:
                x = pd.to_numeric(s[c], errors="coerce").dropna()
                rows.append(dict(population=population, group=str(group), variable=c, n=len(x), missing=len(s)-len(x),
                                 mean=x.mean(), sd=x.std(), median=x.median(), q1=x.quantile(.25), q3=x.quantile(.75),
                                 sum=x.sum() if c == "sex_numeric" else np.nan))
        return rows
    pd.DataFrame(descriptive(el, "eligible", "cohort") + descriptive(main, "primary", "cohort")).to_csv(OUT / "table1_by_cohort.csv", index=False)
    pd.DataFrame(descriptive(main, "primary", E)).to_csv(OUT / "table2_by_event.csv", index=False)
    pvalues=[]
    for c in ["sex_numeric", "qtc", "peak_tail_raw", "traff_score_raw", "entry_age", T]:
        a=pd.to_numeric(main.loc[main[E].eq(0),c], errors="coerce").dropna()
        b=pd.to_numeric(main.loc[main[E].eq(1),c], errors="coerce").dropna()
        if c == "sex_numeric":
            value=fisher_exact([[int(a.sum()),len(a)-int(a.sum())],[int(b.sum()),len(b)-int(b.sum())]]).pvalue
            method="two-sided Fisher exact"
        else:
            value=mannwhitneyu(a,b,alternative="two-sided").pvalue
            method="two-sided Mann-Whitney U"
        pvalues.append(dict(variable=c,n_nonevent=len(a),n_event=len(b),method=method,p=value))
    pd.DataFrame(pvalues).to_csv(OUT / "table2_pvalues.csv",index=False)
    comparison=el.copy()
    comparison["model_inclusion"] = np.where(comparison.included_primary,"included","excluded_missing_primary_covariates")
    pd.DataFrame(descriptive(comparison,"eligible", "model_inclusion")).to_csv(OUT / "included_excluded_comparison.csv",index=False)

    km = el[el.peak_tail.notna()].copy()
    km["dysfunction_pct"] = loss_percent(km.peak_tail_raw).clip(0, 100)
    km["tertile"], bins = pd.qcut(km.dysfunction_pct, 3, labels=["Low", "Middle", "High"], retbins=True)
    km["fixed_group"] = pd.cut(km.dysfunction_pct, [-np.inf,60,90,np.inf], right=False,
                               labels=["Low (<60%)", "Middle (60 to <90%)", "High (>=90%)"])
    km[["cohort", "patient_id", T, E, "dysfunction_pct", "tertile", "fixed_group"]].to_csv(OUT / "km_carriers.csv", index=False)
    risk, survival, groups, logs = [], [], [], []
    for grouping in ["tertile", "fixed_group"]:
        durations = km[T].clip(upper=20)
        events = km[E] * km[T].le(20)  # events after 20 y are censored, never moved to year 20
        lr = multivariate_logrank_test(durations, km[grouping], events)
        logs.append(dict(grouping=grouping, n=len(km), events=int(km[E].sum()), events_to20=int(events.sum()),
                         logrank_chi2=lr.test_statistic, logrank_p=lr.p_value))
        for group, s in km.groupby(grouping, observed=True):
            obs = s[E] * s[T].le(20)
            m = KaplanMeierFitter().fit(s[T].clip(upper=20), obs)
            groups.append(dict(grouping=grouping, group=str(group), n=len(s), events=int(s[E].sum()),
                               events_to20=int(obs.sum()), min_pct=s.dysfunction_pct.min(), max_pct=s.dysfunction_pct.max()))
            for t in [0,5,10,15,20]:
                risk.append(dict(grouping=grouping, group=str(group), year=t, at_risk=int(s[T].ge(t).sum()),
                                 survival=float(m.predict(t))))
            for t, v in m.survival_function_.iloc[:,0].items():
                ci = m.confidence_interval_.loc[t]
                survival.append(dict(grouping=grouping, group=str(group), year=t, survival=v, lower=ci.iloc[0], upper=ci.iloc[1]))
    pd.DataFrame(risk).to_csv(OUT / "km_risk_table.csv", index=False)
    pd.DataFrame(survival).to_csv(OUT / "km_survival.csv", index=False)
    pd.DataFrame(groups).to_csv(OUT / "km_groups.csv", index=False)
    pd.DataFrame(logs).to_csv(OUT / "km_logrank.csv", index=False)
    summary = dict(version="v" + RELEASE, primary=models[0], cohort_interaction=interaction,
                   eligible_n=len(el), eligible_events=int(el[E].sum()), common_n=len(common),
                   common_events=int(common[E].sum()), km_n=len(km), km_events=int(km[E].sum()),
                   tertile_cutpoints_percent=bins.tolist(),
                   definition=DEFINITION,
                   legacy_alias_warning="duration_bblock_to_event_censoring and had_event_on_bblockers are compatibility aliases for v2.3 duration/event; Mayo is not restricted to BB",
                   nri_status="see nri_reclassification.csv; require matching input_sha256",
                   discrimination_bootstrap_status="see discrimination/delta_c_*.csv; require matching input_sha256",
                   source_sha256={inputs.label(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [RAW,META,FEATURES,CURRENT]},
                   private_configuration_sha256=inputs.private_configuration())
    for p in [registry.FRANCE_SRC, registry.FRANCE_RETURN, registry.JAPAN_SRC, SNAPSHOT]:
        summary["source_sha256"][inputs.label(p)] = hashlib.sha256(p.read_bytes()).hexdigest()
    summary["pending_scope_decision"] = "None; all sites use missense variants only"
    summary["v2_7_rules"] = dict(start_loss="excluded (not missense)", duplication="in-frame duplication measured; its assay key corrected (registry table ASSAY_KEY_FIX)",
                                 mayo_index_event="event on beta-blocker start day not counted; carrier followed forward",
                                 label_alias="documented label aliases applied (registry table LABEL_ALIAS)",
                                 mayo_index_events_not_counted=int(df.get("index_events_not_counted", pd.Series(dtype=float)).fillna(0).sum()),
                                 identity_sensitivity_swaps=identity_swaps)
    summary["v2_8_rule"] = dict(unresolved_identity_registry_entries=len(tables().FRANCE_IDENTITY_UNRESOLVED),
                                excluded_records=int(df.get("identity_unresolved", pd.Series(dtype=bool)).eq(True).sum()),
                                add_back_models=["with_unresolved_as_protein", "with_unresolved_as_cdna"])
    summary["v2_9_rule"] = dict(scope="missense only; in-frame variants excluded even when peak tail was measured",
                                measured_inframe_left_scope=int((df.is_inframe.eq(True) & df.peak_tail_measured.eq(True)).sum()))
    summary["clinvar_rule"] = "P/LP=1; B/LB, VUS, not found, conflicting and not provided=0; identity discrepancies unresolved; source descriptions preserved"
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2, default=str)+"\n")
    print(json.dumps({k:summary[k] for k in ["primary", "eligible_n", "eligible_events", "common_n", "common_events", "cohort_interaction"]}, indent=2), flush=True)
    return df, pd.DataFrame(models)


def main():
    """Step 04: the first-visit cohort and its models."""
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Write an isolated verification build here")
    args=parser.parse_args()
    run(args.out)


if __name__ == "__main__":
    main()
