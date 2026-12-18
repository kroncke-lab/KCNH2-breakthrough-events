"""Step 11b: every number printed in a display item of release 2.13, persisted in one hashed file.

Reads the release 2.13 analysis dataset and the aggregate outputs of step 11 and writes, to
results/documented_treatment_v2.13/figure_data/:
  - display_values.json   every value that Tables 1, 2, S1-S3, Figures 1-3, S1-S5 and their legends and notes print:
                          model estimates (copied from figure_values.json and checked), every term of every displayed
                          Cox model, likelihood-ratio tests, C-indices, descriptive statistics and their tests, cohort
                          flow, Kaplan-Meier cut points, numbers at risk, risks and log-rank tests at the printed
                          times, and the counts quoted in legends and table notes;
  - km_curves_grid.csv    the Kaplan-Meier curves drawn in Figures 1, S2 and S5, evaluated on a fixed time grid
                          (km_public_grid_per_year in config/analysis.yaml) so that no event day can be read from it;
  - model_terms.csv       every term of every displayed Cox model (Python, lifelines);
  - r_verification.csv    the same models refitted in R (r/verify_models.R), term by term, with the differences;
  - manifest.json         SHA-256 and a one-line description of every file in figure_data/, the software versions
                          and the inputs read.
The display renderers (figures/displays.py) read only the public copy of these files. Nothing is resampled here; the
bootstrap and imputation results are read from step 11.
"""
from __future__ import annotations

import json
import platform
from decimal import ROUND_HALF_UP, Decimal
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import lifelines
import numpy as np
import pandas as pd
import scipy
from lifelines import KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test
from scipy.stats import chi2, chi2_contingency, fisher_exact, mannwhitneyu

from kcnh2_breakthrough import runtime
from kcnh2_breakthrough.private_registry import synthetic_mode
from kcnh2_breakthrough.config import (
    KM_DISPLAY_HORIZON_YEARS, KM_DISPLAY_TIMES_YEARS, KM_EXACT_TIME_NOTE_YEARS, KM_PUBLIC_GRID_PER_YEAR, PERCENT_WT_PER_RAW_UNIT,
    PORE_FIRST_RESIDUE, PORE_LAST_RESIDUE, QTC_MAX_MS, QTC_MIN_MS, QTC_UNIT_MS, R_PARITY_ROBUST_CI_RTOL,
    R_VERIFICATION_COEF_SE_TOL, R_VERIFICATION_LOGLIK_ATOL, R_VERIFICATION_P_ATOL, R_VERIFICATION_RTOL, RELEASE, USA_RECENT_QTC_MAX_LAG_DAYS,
    QTC_SENSITIVITY_BELOW_MS, QTC_SUBGROUP_MAX_MS, QTC_SWEEP_MS,
)
from kcnh2_breakthrough.models import figure_values as fd
from kcnh2_breakthrough.models import documented_treatment as models
from kcnh2_breakthrough.models.specifications import BASE, INTERACTION_TERMS, PRIMARY, SITES, SPECS, samples
from kcnh2_breakthrough.paths import REPO as ROOT

FORMAT = "kcnh2-display-values/1"
OUT = fd.OUT
DISPLAY_VALUES = OUT / "display_values.json"
KM_GRID = OUT / "km_curves_grid.csv"
MODEL_TERMS = OUT / "model_terms.csv"
R_VERIFICATION = OUT / "r_verification.csv"
MANIFEST = OUT / "manifest.json"
R_PROGRAM = ROOT / "r/verify_models.R"
T, E = "duration", "event"
GROUPS = ("Low", "Middle", "High")            # thirds of peak tail current loss, as named by step 11
# figure_values.json `fits` keys that a display item prints (Figure 3, S3, S4 and the legends).
DISPLAYED_FITS = ("All sites", *SITES, "primary_robust", "age", "by_site", "by_sex", "attained_age", "pore",
                  "imputed", "imputed_stratified", "recent", "bb_clock_delayed", "ignore_stops", "specialist",
                  "prior_base", "prior_adj", *(f"omit_{s}" for s in SITES), "europe", "clinvar", "plp", "other",
                  "current_joint", "trafficking_joint")
# Files of figure_data/ and what they hold (manifest.json).
DESCRIPTIONS = {
    "figure_values.json": "Step 11: estimates drawn in the figures (hazard ratios, intervals, tests, discrimination, "
                          "flow), with the R checks of step 11 (private; superseded for display by display_values.json)",
    "km_summary.json": "Step 11: Kaplan-Meier cohorts and third cut points (private)",
    "km_survival.csv": "Step 11: Kaplan-Meier step functions at every event and censoring time (private; quasi "
                       "individual)",
    "km_groups.csv": "Step 11: size and events of each third (private)",
    "km_risk_table.csv": "Step 11: numbers at risk and survival at 0, 5, 10, 15 and 20 years (private)",
    "km_logrank.csv": "Step 11: log-rank tests at 15 and 20 years (private)",
    "display_values.json": "Step 11b: every number printed in Tables 1, 2, S1-S3, Figures 1-3, S1-S5 and their "
                           "legends and notes (public)",
    "km_curves_grid.csv": "Step 11b: Kaplan-Meier curves of Figures 1, S2 and S5 on a fixed time grid (public)",
    "model_terms.csv": "Step 11b: every term of every displayed Cox model, lifelines (public)",
    "r_verification.csv": "Step 11b: every displayed Cox model refitted in R survival, term by term, with the "
                          "differences from lifelines (public)",
}


# ----------------------------------------------------------------------------------------------------- models
def _term_values(m, term):
    r = m.summary.loc[term]
    return dict(coef=float(r["coef"]), se=float(r["se(coef)"]), hr=float(r["exp(coef)"]),
                lower=float(r["exp(coef) lower 95%"]), upper=float(r["exp(coef) upper 95%"]), z=float(r["z"]),
                p=float(r["p"]))


def fit_models(frames: dict) -> tuple[dict, dict]:
    """Fit every displayed model (models/specifications.py); return the persisted records and the rows each used."""
    records, used = {}, {}
    for spec in SPECS:
        frame = frames[spec.sample]
        m, s, warnings_text = models.fit(frame, list(spec.terms), strata=spec.strata, entry=spec.entry)
        rec = dict(sample=spec.sample, terms=list(spec.terms), strata=spec.strata, entry=spec.entry,
                   displays=list(spec.displays), n=len(s), events=int(s[E].sum()),
                   variants=int(s.variant_id.nunique()), log_likelihood=float(m.log_likelihood_),
                   concordance=float(m.concordance_index_), fit_warnings=warnings_text,
                   coefficients={t: _term_values(m, t) for t in spec.terms})
        if spec.robust:
            mr, _, _ = models.fit(frame, list(spec.terms), strata=spec.strata, entry=spec.entry, robust=True)
            rec["robust"] = {t: {k: v for k, v in _term_values(mr, t).items() if k in ("se", "lower", "upper", "p")}
                             for t in spec.terms}
        records[spec.name] = rec
        used[spec.name] = s
    return records, used


def check_against_step11(records: dict, fv: dict) -> float:
    """The refitted models must reproduce every figure_values.json estimate they correspond to; return the largest
    relative difference (zero when both computations are identical)."""
    worst = 0.0
    for spec in SPECS:
        rec = records[spec.name]
        for key, term in spec.fits:
            f, c = fv["fits"][key], rec["coefficients"][term]
            if (f["n"], f["events"], f["variants"]) != (rec["n"], rec["events"], rec["variants"]):
                raise ValueError(f"model {spec.name}: sample differs from step 11 ({key})")
            for k in ("hr", "lower", "upper", "p"):
                np.testing.assert_allclose(c[k], f[k], rtol=1e-12, atol=0, err_msg=f"{spec.name} {k} vs {key}")
                worst = max(worst, abs(c[k] - f[k]) / abs(f[k]))
    rob, prim = records["primary"]["robust"]["peak_tail"], fv["fits"]["primary_robust"]
    for k in ("lower", "upper", "p"):
        np.testing.assert_allclose(rob[k], prim[k], rtol=1e-12, atol=0, err_msg=f"primary robust {k}")
    return worst


def lr_test(full: dict, reduced: dict, df: int) -> dict:
    """Likelihood-ratio test between two nested persisted models."""
    stat = float(max(0.0, 2 * (full["log_likelihood"] - reduced["log_likelihood"])))
    return dict(chi2=stat, df=df, p=float(chi2.sf(stat, df)))


# ------------------------------------------------------------------------------------------- R verification
def r_verification(records: dict, used: dict, scratch: Path) -> tuple[pd.DataFrame, dict]:
    """Refit every displayed model in R and compare every term (estimate, SE, CI, P, log-likelihood)."""
    spec_rows, frames = [], []
    term_cols = sorted({t for s in SPECS for t in s.terms})
    for spec in SPECS:
        s = used[spec.name]
        f = pd.DataFrame({"model": spec.name,
                          "start": s[spec.entry].to_numpy() if spec.entry else 0.0,
                          "stop": s[T].to_numpy(), "event": s[E].to_numpy(),
                          "strata": s[spec.strata].to_numpy() if spec.strata else np.nan,
                          "variant_id": s.variant_id.to_numpy()})
        for t in term_cols:
            f[t] = s[t].to_numpy(dtype=float) if t in spec.terms else np.nan
        frames.append(f)
        spec_rows.append(dict(model=spec.name, terms=" ".join(spec.terms), strata=spec.strata or "",
                              left_truncated=bool(spec.entry), robust=bool(spec.robust)))
    spec_csv, frame_csv, out_csv = scratch / "specifications.csv", scratch / "model_frames.csv", scratch / "r_fits.csv"
    pd.DataFrame(spec_rows).to_csv(spec_csv, index=False)
    pd.concat(frames, ignore_index=True).to_csv(frame_csv, index=False)
    done = subprocess.run([runtime.require_rscript(), "--vanilla", str(R_PROGRAM), str(spec_csv), str(frame_csv),
                           str(out_csv)], capture_output=True, text=True)
    if done.returncode != 0:
        raise RuntimeError("r/verify_models.R failed:\n" + done.stderr[-2000:])
    r = pd.read_csv(out_csv, float_precision="round_trip")
    versions = r_versions()
    rows = []
    for spec in SPECS:
        rec = records[spec.name]
        rr = r[r.model.eq(spec.name)].set_index("term")
        if sorted(rr.index) != sorted(spec.terms):
            raise ValueError(f"R model {spec.name}: terms differ")
        compare_c = spec.strata is None and spec.entry is None
        for t in spec.terms:
            py, rt = rec["coefficients"][t], rr.loc[t]
            row = dict(model=spec.name, term=t, n=rec["n"], events=rec["events"],
                       r_n=int(rt.n), r_events=int(rt.events))
            rel = []
            for k in ("coef", "se", "hr", "lower", "upper", "p"):
                row[f"python_{k}"], row[f"r_{k}"] = py[k], float(rt[k])
            for k in ("se", "hr", "lower", "upper"):
                rel.append(abs(py[k] - float(rt[k])) / abs(float(rt[k])))
            row["max_rel_diff"] = max(rel)
            row["coef_diff_in_se"] = abs(py["coef"] - float(rt.coef)) / float(rt.se)
            row["abs_diff_p"] = abs(py["p"] - float(rt.p))
            row["python_log_likelihood"], row["r_log_likelihood"] = rec["log_likelihood"], float(rt.log_likelihood)
            row["abs_diff_log_likelihood"] = abs(rec["log_likelihood"] - float(rt.log_likelihood))
            row["python_concordance"] = rec["concordance"] if compare_c else np.nan
            row["r_concordance"] = float(rt.concordance) if compare_c else np.nan
            row["abs_diff_concordance"] = abs(row["python_concordance"] - row["r_concordance"]) if compare_c else np.nan
            if spec.robust:
                pr = rec["robust"][t]
                row.update(python_robust_lower=pr["lower"], r_robust_lower=float(rt.robust_lower),
                           python_robust_upper=pr["upper"], r_robust_upper=float(rt.robust_upper))
                row["max_rel_diff_robust"] = max(abs(pr[k] - float(rt[f"robust_{k}"])) / float(rt[f"robust_{k}"])
                                                 for k in ("lower", "upper"))
            else:
                row.update(python_robust_lower=np.nan, r_robust_lower=np.nan, python_robust_upper=np.nan,
                           r_robust_upper=np.nan, max_rel_diff_robust=np.nan)
            row["within_tolerance"] = bool(
                (row["n"], row["events"]) == (row["r_n"], row["r_events"])
                and (row["max_rel_diff"] <= R_VERIFICATION_RTOL or row["coef_diff_in_se"] <= R_VERIFICATION_COEF_SE_TOL)
                and row["abs_diff_p"] <= R_VERIFICATION_P_ATOL
                and row["abs_diff_log_likelihood"] <= R_VERIFICATION_LOGLIK_ATOL
                and (not compare_c or row["abs_diff_concordance"] <= R_VERIFICATION_P_ATOL)
                and (not spec.robust or row["max_rel_diff_robust"] <= R_PARITY_ROBUST_CI_RTOL))
            rows.append(row)
    table = pd.DataFrame(rows)
    bad = table[~table.within_tolerance]
    if len(bad):
        raise ValueError("R verification outside tolerance: " + ", ".join(sorted(set(bad.model + ":" + bad.term))))
    summary = dict(
        program="r/verify_models.R", models=int(table.model.nunique()), terms=len(table), **versions,
        max_rel_diff=float(table.max_rel_diff.max()), max_coef_diff_in_se=float(table.coef_diff_in_se.max()),
        terms_passing_on_the_se_scale=int((table.max_rel_diff > R_VERIFICATION_RTOL).sum()), max_abs_diff_p=float(table.abs_diff_p.max()),
        max_abs_diff_log_likelihood=float(table.abs_diff_log_likelihood.max()),
        max_abs_diff_concordance=float(table.abs_diff_concordance.max()),
        max_rel_diff_robust=float(table.max_rel_diff_robust.max()),
        tolerances=dict(rel=R_VERIFICATION_RTOL, coef_in_se=R_VERIFICATION_COEF_SE_TOL, p_abs=R_VERIFICATION_P_ATOL, log_likelihood_abs=R_VERIFICATION_LOGLIK_ATOL,
                        robust_rel=R_PARITY_ROBUST_CI_RTOL),
        not_refitted_in_r=["Rubin-pooled multiple-imputation estimates (Figure S4 rows on imputed QTc)",
                           "bootstrap intervals (computed by step 11: R for Table 2, Python for Figure S3 and Table S3)"],
    )
    return table, summary


def r_versions() -> dict:
    """R and survival versions of the Rscript on PATH."""
    out = subprocess.run([runtime.require_rscript(), "--vanilla", "-e",
                          'cat(paste(getRversion()), paste(packageVersion("survival")))'],
                         capture_output=True, text=True, check=True).stdout.split()
    return dict(r=out[0], survival=out[1])


# -------------------------------------------------------------------------------------------- descriptives
def half_up(x, nd: int) -> float:
    """x rounded half up to nd decimals from its 12-significant-digit value (the rule of the table renderer,
    figures/display_tables.fnum), so that the stored value prints exactly as computed."""
    return float(Decimal(f"{float(x):.12g}").quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP))


def quartiles(values, nd: int) -> list | None:
    """25th, 50th and 75th percentiles (numpy linear interpolation) of the non-missing values, stored at the printed
    precision (nd decimals) so that no unrounded patient value is released; None for fewer than two values (a single
    patient's value is never stored)."""
    v = pd.to_numeric(pd.Series(values), errors="coerce").dropna()
    return [half_up(x, nd) for x in np.percentile(v, [25, 50, 75])] if len(v) > 1 else None


# Continuous descriptives of Tables 1 and S1: (column, scale, printed decimals). The printed decimals are those of
# figures/display_tables.CONTINUOUS (checked by tests/test_displays.py).
CONTINUOUS = (("entry_age", 1, 1), ("qtc_original_ms", 1, 0), (T, 1, 1), ("peak_tail_raw", PERCENT_WT_PER_RAW_UNIT, 1))
PERSON_YEARS_DECIMALS = 1   # person-years are printed only inside the rate per 100 patient-years (two decimals)


def table1(el: pd.DataFrame, pr: pd.DataFrame) -> dict:
    """Table 1 values by site and in all sites (primary cohort) and the counts of its notes."""
    groups = {s: pr[pr.cohort.eq(s)] for s in SITES} | {"total": pr}
    cols = {}
    for key, g in groups.items():
        cols[key] = dict(patients=len(g), events=int(g[E].sum()), person_years=half_up(g[T].sum(), PERSON_YEARS_DECIMALS),
                         variants=int(g.variant_id.nunique()), male=int((g.sex_numeric == 1).sum()),
                         quartiles={c: quartiles(g[c] * scale, nd) for c, scale, nd in CONTINUOUS})
    usa = pr[pr.cohort.eq("usa")]
    complete_base = el.dropna(subset=list(BASE))
    return dict(columns=cols, followed=len(el), omitted=len(el) - len(pr),
                japan_primary=int(pr.cohort.eq("japan").sum()), japan_followed=int(el.cohort.eq("japan").sum()),
                usa_primary=len(usa), usa_qtc_on_or_before_start=int((~usa.qtc_on_prescription).sum()),
                omitted_missing_current=int(complete_base.peak_tail.isna().sum()))


def table_s1(el: pd.DataFrame, pr: pd.DataFrame) -> dict:
    """Table S1: primary patients by event status, patients not included, and the tests of event versus no event."""
    ev, ne, na_ = pr[pr[E] == 1], pr[pr[E] == 0], el[~el.included_primary]
    site_table = np.array([[int((g.cohort == c).sum()) for c in SITES] for g in (ev, ne)])
    male_ev, male_ne = int(ev.sex_numeric.sum()), int(ne.sex_numeric.sum())
    nas = na_.sex_numeric.dropna()
    out = dict(
        n_event=len(ev), n_no_event=len(ne), n_not_included=len(na_),
        site={c: dict(event=int((ev.cohort == c).sum()), no_event=int((ne.cohort == c).sum()),
                      not_included=int((na_.cohort == c).sum())) for c in SITES},
        p_site=float(chi2_contingency(site_table)[1]),
        male=dict(event=male_ev, no_event=male_ne, not_included=int(nas.sum()), not_included_known=len(nas)),
        p_male=float(fisher_exact([[male_ev, len(ev) - male_ev], [male_ne, len(ne) - male_ne]]).pvalue),
        continuous={}, not_included_events=int(na_[E].sum()),
        missing_qtc=int(na_[list(BASE)].isna().any(axis=1).sum()),
        missing_current=int((na_[list(BASE)].notna().all(axis=1) & na_.peak_tail.isna()).sum()),
        japan_missing_qtc=int(na_[na_.cohort.eq("japan")][list(BASE)].isna().any(axis=1).sum()),
    )
    if out["missing_qtc"] + out["missing_current"] != len(na_):
        raise ValueError("every patient not included must lack QTc or peak tail current")
    for col, scale, nd in CONTINUOUS:
        x = pd.to_numeric(ev[col], errors="coerce").dropna() * scale
        y = pd.to_numeric(ne[col], errors="coerce").dropna() * scale
        z = pd.to_numeric(na_[col], errors="coerce").dropna() * scale
        out["continuous"][col] = dict(event=quartiles(x, nd), no_event=quartiles(y, nd),
                                      p=float(mannwhitneyu(x, y).pvalue), not_included=quartiles(z, nd),
                                      not_included_known=len(z))
    return out


def table_s2(pr: pd.DataFrame, fv: dict) -> dict:
    """ClinVar classifications (labels of the snapshot) in the primary cohort: events and patients. Patients whose
    variant has no ClinVar group (identity unresolved against the snapshot; none at release 2.13) are counted apart."""
    by, unclassified = {}, {}
    for desc, g in pr.groupby(pr.clinvar_description.astype(str), sort=True):
        codes = set(g.clinvar_binary.dropna().astype(int))
        if len(codes) > 1 or (codes and g.clinvar_binary.isna().any()):
            raise ValueError("a ClinVar label maps to more than one group")
        if not codes:
            unclassified[desc] = dict(events=int(g[E].sum()), patients=len(g))
            continue
        by[desc] = dict(events=int(g[E].sum()), patients=len(g), plp=int(codes.pop()))
    for code, key in ((1, "plp"), (0, "other")):
        g = pr[pr.clinvar_binary.eq(code)]
        if (len(g), int(g[E].sum())) != (fv["fits"][key]["n"], fv["fits"][key]["events"]):
            raise ValueError(f"ClinVar group {key} differs from the Figure S4 row")
    benign = bool(pr.clinvar_description.astype(str).str.contains("enign").any())
    return dict(classes=by, unclassified=unclassified, benign_or_likely_benign_present=benign, patients=len(pr),
                events=int(pr[E].sum()))


def table_s3() -> dict:
    """Held-out-site discrimination (step 11 outputs, copied as stored)."""
    folder = fd.RELEASE / "exploratory_heldout_sites"
    summ = json.loads((folder / "summary.json").read_text())
    h = pd.read_csv(folder / "heldout_site_concordance.csv", float_precision="round_trip").set_index("site")
    rows = {}
    for site, r in h.iterrows():
        rows[site] = {k: (None if pd.isna(v) else (int(v) if k in ("n", "events") else float(v))) for k, v in r.items()}
    return dict(rows=rows, fixed_draws=summ["fixed_draws"], fixed_ci=summ["fixed_ci"], refit_ci=summ["refit_ci"],
                refit_draws_attempted=summ["refit_draws_attempted"],
                refit_draws_successful=summ["refit_draws_successful"], seed=summ["seed"])


# ---------------------------------------------------------------------------------------------- Kaplan-Meier
def kaplan_meier(d: pd.DataFrame, fv: dict) -> tuple[dict, pd.DataFrame]:
    """Kaplan-Meier values printed in Figures 1 and S2 and the grid curves drawn there (from the step 11 tables)."""
    summ = json.loads((OUT / "km_summary.json").read_text())
    surv = pd.read_csv(OUT / "km_survival.csv", float_precision="round_trip")
    groups = pd.read_csv(OUT / "km_groups.csv", float_precision="round_trip")
    risk = pd.read_csv(OUT / "km_risk_table.csv", float_precision="round_trip")
    logrank = pd.read_csv(OUT / "km_logrank.csv", float_precision="round_trip")
    grid = np.arange(KM_DISPLAY_HORIZON_YEARS * KM_PUBLIC_GRID_PER_YEAR + 1) / KM_PUBLIC_GRID_PER_YEAR
    out, curves = {}, []
    for grouping, population, s in (("tertile", d[d.peak_tail.notna()], summ),
                                    ("tertile_primary", d[d.included_primary], summ["primary"])):
        pct = (population.peak_tail_raw * PERCENT_WT_PER_RAW_UNIT).clip(0, 100)
        third = pd.qcut(pct, 3, labels=list(GROUPS)).astype(str)
        g = groups[groups.grouping.eq(grouping)].set_index("group")
        lr = logrank[logrank.grouping.eq(grouping) & logrank.horizon.eq(KM_DISPLAY_HORIZON_YEARS)].iloc[0]
        rk = risk[risk.grouping.eq(grouping)].set_index(["group", "year"])
        entry = dict(n=int(s["n"]), events=int(s["events"]), cutpoints_percent=[float(x) for x in s["tertile_cutpoints_percent"]],
                     logrank=dict(horizon_years=KM_DISPLAY_HORIZON_YEARS, n=int(lr.n), chi2=float(lr.logrank_chi2),
                                  p=float(lr.logrank_p)),
                     groups={}, grid_per_year=KM_PUBLIC_GRID_PER_YEAR)
        for grp in GROUPS:
            if int((third == grp).sum()) != int(g.loc[grp, "n"]):
                raise ValueError("thirds differ from the step 11 Kaplan-Meier groups")
            members = population[third.eq(grp).to_numpy()]
            exact = {str(t): int((np.isclose(members[T], t) & members[E].eq(1)).sum())
                     for t in KM_EXACT_TIME_NOTE_YEARS}
            entry["groups"][grp] = dict(
                n=int(g.loc[grp, "n"]), events=int(g.loc[grp, "events"]),
                risk={str(t): dict(at_risk=int(rk.loc[(grp, t), "at_risk"]), survival=float(rk.loc[(grp, t), "survival"]))
                      for t in KM_DISPLAY_TIMES_YEARS},
                events_exactly_at={k: v for k, v in exact.items()})
            c = surv[surv.grouping.eq(grouping) & surv.group.eq(grp)].sort_values("year")
            idx = np.searchsorted(c.year.to_numpy(), grid, side="right") - 1
            if (idx < 0).any():
                raise ValueError("Kaplan-Meier curve does not start at time 0")
            curves.append(pd.DataFrame(dict(grouping=grouping, group=grp, year=grid,
                                            survival=c.survival.to_numpy()[idx], lower=c.lower.to_numpy()[idx],
                                            upper=c.upper.to_numpy()[idx])))
            at_h = curves[-1].survival.iloc[-1]
            if not np.isclose(at_h, entry["groups"][grp]["risk"][str(KM_DISPLAY_HORIZON_YEARS)]["survival"], rtol=0, atol=1e-12):
                raise ValueError("grid curve and risk table disagree at the display horizon")
        out[grouping] = entry
    return out, pd.concat(curves, ignore_index=True)


def km_by_thirds(frame: pd.DataFrame, cuts: tuple, grouping: str) -> tuple[dict, pd.DataFrame]:
    """Kaplan-Meier values and grid curves by thirds of peak tail current loss in a subgroup, with given cut points
    (Figure S5 uses the Figure 1 cut points)."""
    a, b = cuts
    pct = frame.peak_tail_raw * PERCENT_WT_PER_RAW_UNIT
    third = pd.Series(np.where(pct <= a, "Low", np.where(pct <= b, "Middle", "High")), index=frame.index)
    h = KM_DISPLAY_HORIZON_YEARS
    grid = np.arange(h * KM_PUBLIC_GRID_PER_YEAR + 1) / KM_PUBLIC_GRID_PER_YEAR
    lr = multivariate_logrank_test(frame[T].clip(upper=h), third, frame[E] * frame[T].le(h))
    entry = dict(n=len(frame), events=int(frame[E].sum()), cutpoints_percent=[None, float(a), float(b), None],
                 logrank=dict(horizon_years=h, n=len(frame), chi2=float(lr.test_statistic), p=float(lr.p_value)),
                 groups={}, grid_per_year=KM_PUBLIC_GRID_PER_YEAR)
    curves = []
    for grp in GROUPS:
        sg = frame[third.eq(grp)]
        kmf = KaplanMeierFitter().fit(sg[T], sg[E])
        sf = kmf.survival_function_.iloc[:, 0]
        ci = kmf.confidence_interval_survival_function_
        times = sf.index.to_numpy()
        entry["groups"][grp] = dict(
            n=len(sg), events=int(sg[E].sum()),
            risk={str(t): dict(at_risk=int(sg[T].ge(t).sum()), survival=float(sf.loc[:t].iloc[-1]))
                  for t in KM_DISPLAY_TIMES_YEARS},
            events_exactly_at={str(t): int((np.isclose(sg[T], t) & sg[E].eq(1)).sum()) for t in KM_EXACT_TIME_NOTE_YEARS})
        idx = np.searchsorted(times, grid, side="right") - 1
        curves.append(pd.DataFrame(dict(grouping=grouping, group=grp, year=grid, survival=sf.to_numpy()[idx],
                                        lower=ci.iloc[:, 0].to_numpy()[idx], upper=ci.iloc[:, 1].to_numpy()[idx])))
    return entry, pd.concat(curves, ignore_index=True)


def qtc_subgroups(records: dict) -> dict:
    """Figure S5 legend values (exploratory analysis): the QTc subgroup, the sensitivity threshold, the hazard ratio at every
    threshold of the sweep and the interaction tests (split and continuous QTc)."""
    def cox(name):
        r = records[name]
        return dict(n=r["n"], events=r["events"], **{k: r["coefficients"]["peak_tail"][k] for k in ("hr", "lower", "upper", "p")})
    sweep = {f"{op}_{c}": cox(f"qtc_{op}_{c}") for c in QTC_SWEEP_MS for op in ("le", "lt")}
    return dict(
        exploratory=True, subgroup_max_ms=QTC_SUBGROUP_MAX_MS, sensitivity_below_ms=QTC_SENSITIVITY_BELOW_MS,
        sweep_ms=list(QTC_SWEEP_MS), sweep=sweep,
        subgroup=sweep[f"le_{QTC_SUBGROUP_MAX_MS}"], sensitivity=sweep[f"lt_{QTC_SENSITIVITY_BELOW_MS}"],
        interaction_split=lr_test(records["qtc_split_full"], records["qtc_split_reduced"], 1),
        interaction_continuous=lr_test(records["qtc_continuous_full"], records["primary"], 1),
    )


# ----------------------------------------------------------------------------------------- legend counts
def imputation_counts(fv: dict) -> dict:
    """Imputations and the source of the imputed QTc values, at the level of detail the Figure S4 legend prints
    (the site-by-source table of step 11 has cells of 1-4 that the article does not print)."""
    mi = pd.read_csv(fd.RELEASE / "qtc_imputation/qtc_mi_models.csv")
    row = mi.query("model_id == 'mi_all' and covariate == 'peak_tail'").iloc[0]
    if (int(row.qtc_imputed), int(row.n)) != (fv["fits"]["imputed"]["missing"], fv["fits"]["imputed"]["n"]):
        raise ValueError("imputation counts differ from figure_values.json")
    src = pd.read_csv(fd.RELEASE / "qtc_imputation/qtc_mi_sources.csv")
    if not set(src.src_A) <= {"observed", "S1", "S2", "S3"} or not set(src[src.src_A.eq("S3")].cohort) <= {"usa"}:
        raise ValueError("unexpected QTc source codes in qtc_mi_sources.csv")
    pre, later, other = (src[src.src_A.eq(code)] for code in ("S1", "S3", "S2"))
    out = dict(imputations=int(row.imputations), patients=int(row.n), imputed=int(row.qtc_imputed),
               pre_treatment_qtc=int(pre.n.sum()), pre_treatment_qtc_japan=int(pre.loc[pre.cohort.eq("japan"), "n"].sum()),
               usa_first_later_ecg=int(later.n.sum()), other_covariates_only=int(other.n.sum()))
    if out["pre_treatment_qtc"] + out["usa_first_later_ecg"] + out["other_covariates_only"] != out["imputed"]:
        raise ValueError("imputation sources do not add up to the imputed patients")
    return out


def main() -> None:
    """Step 11b: compute and write display_values.json, km_curves_grid.csv, model_terms.csv, r_verification.csv
    and manifest.json (see the module docstring)."""
    raw = fd.load()                       # models: the frame exactly as step 11 reads it
    d = raw.copy()                        # tables: flags as booleans
    for c in ("eligible", "included_primary", "included_common", "qtc_on_prescription"):
        d[c] = d[c].astype(str).str.lower().eq("true")
    fv = json.loads((OUT / "figure_values.json").read_text())
    for name, digest in fv["km_sha256"].items():
        if fd.extra.sha(OUT / name) != digest:
            raise ValueError(f"{name} differs from the hash recorded in figure_values.json")
    release_summary = json.loads((fd.RELEASE / "summary.json").read_text())
    specialist_input = pd.read_csv(fd.SPECIALIST, float_precision="round_trip")
    frames = samples(raw, specialist_input, (PORE_FIRST_RESIDUE, PORE_LAST_RESIDUE))
    records, used = fit_models(frames)
    step11_max_rel = check_against_step11(records, fv)

    el, pr = d[d.eligible], d[d.included_primary]
    if (len(el), len(pr)) != (sum(r["followed"] for r in fv["flow"]), fv["fits"]["All sites"]["n"]):
        raise ValueError("analysis dataset and figure_values.json disagree on the cohort sizes")

    tests = dict(
        primary_lr=lr_test(records["primary"], records["primary_base"], 1),
        multivariable_lr=lr_test(records["multivariable_with"], records["multivariable_without"], 1),
        interaction_site_covariate=lr_test(records["interaction_site_covariate_full"],
                                           records["interaction_site_covariate_reduced"], len(INTERACTION_TERMS)),
        interaction_site_stratified=lr_test(records["interaction_site_stratified_full"], records["by_site"],
                                            len(INTERACTION_TERMS)),
    )
    for mine, key in (("interaction_site_covariate", "primary_lr_site_covariate"),
                      ("interaction_site_stratified", "sensitivity_lr_site_stratified")):
        ref = fv["interaction"][key]
        np.testing.assert_allclose([tests[mine]["chi2"], tests[mine]["p"]], [ref["chi2"], ref["p"]], rtol=1e-10)
        tests[mine] = dict(ref)                       # printed values: as persisted by step 11
    lr_cur = lr_test(records["current_joint"], records["trafficking_separate"], 1)["p"]
    lr_tra = lr_test(records["current_joint"], records["current_separate"], 1)["p"]
    np.testing.assert_allclose([lr_cur, lr_tra], [fv["assays"]["current"]["lr_p"], fv["assays"]["trafficking"]["lr_p"]],
                               rtol=1e-10)
    np.testing.assert_allclose(
        [records["current_separate"]["concordance"] - records["common_base"]["concordance"],
         records["trafficking_separate"]["concordance"] - records["common_base"]["concordance"]],
        [fv["assays"]["current"]["gain"], fv["assays"]["trafficking"]["gain"]], rtol=1e-10)

    disc = pd.read_csv(fd.RELEASE / "discrimination/delta_c_primary.csv", float_precision="round_trip").iloc[0]
    if disc.input_sha256 != fd.extra.sha(fd.CSV) or (int(disc.n), int(disc.events)) != (len(pr), int(pr[E].sum())):
        raise ValueError("delta_c_primary.csv is not from this analysis dataset")
    for col, model in (("c_base_apparent", "primary_base"), ("c_full_apparent", "primary")):
        if not np.isclose(records[model]["concordance"], disc[col]):
            raise ValueError("R and lifelines apparent C-indices differ")
    discrimination = dict(primary={k: (json.loads(disc[k]) if k == "apparent_gain_ci" else
                                       int(disc[k]) if k in ("n", "events", "variants", "successful", "attempted", "seed")
                                       else float(disc[k]))
                                   for k in ("n", "events", "c_base_apparent", "c_full_apparent", "delta_c_apparent",
                                             "apparent_gain_ci", "c_base_corrected", "c_full_corrected",
                                             "delta_c_corrected", "successful", "attempted", "seed")},
                          multivariable=dict(c_without=records["multivariable_without"]["concordance"],
                                             c_with=records["multivariable_with"]["concordance"]))

    mv = used["multivariable_with"]           # complete cases of the Figure 2 terms (all primary patients at 2.13)
    if len(used["multivariable_without"]) != len(mv):
        raise ValueError("the two Figure 2 models must use the same patients")
    multivariable = dict(n=len(mv), events=int(mv[E].sum()), variants=int(mv.variant_id.nunique()),
                         pore_patients=int(mv.pore.sum()), clinvar_plp_patients=int(mv.clinvar_binary.sum()),
                         primary_patients_without_clinvar_group=int(len(frames["primary_pore"]) - len(mv)),
                         models=["multivariable_without", "multivariable_with"])
    km, grid = kaplan_meier(d, fv)
    cuts = tuple(km["tertile_primary"]["cutpoints_percent"][1:3])
    main_raw = raw[raw.included_primary].reset_index(drop=True)
    qtc = qtc_subgroups(records)
    sub_le = main_raw[main_raw.qtc_original_ms.le(QTC_SUBGROUP_MAX_MS)]
    sub_lt = main_raw[main_raw.qtc_original_ms.lt(QTC_SENSITIVITY_BELOW_MS)]
    km["qtc_subgroup"], grid_s5 = km_by_thirds(sub_le, cuts, "qtc_subgroup")
    qtc["sensitivity"]["logrank"] = km_by_thirds(sub_lt, cuts, "qtc_sensitivity")[0]["logrank"]
    if (km["qtc_subgroup"]["n"], km["qtc_subgroup"]["events"]) != (qtc["subgroup"]["n"], qtc["subgroup"]["events"]):
        raise ValueError("Figure S5 Kaplan-Meier and Cox samples differ")
    grid = pd.concat([grid, grid_s5], ignore_index=True)
    japan = release_summary["japan"]
    flow = {r["site"]: r for r in fv["flow"]}
    if (japan["in_scope"], japan["followup"]) != (flow["japan"]["registry"], flow["japan"]["followed"]):
        raise ValueError("Japanese counts differ between summary.json and the flow")
    if sum(r["followed"] for r in fv["flow"]) != km["tertile"]["n"]:
        raise ValueError("every followed patient must be in the all-patient Kaplan-Meier figure")
    specialist_france = int(specialist_input.cohort.eq("france").sum())
    s2 = table_s2(pr, fv)
    n_hi, n_lo = int((pr.qtc_original_ms > QTC_MAX_MS).sum()), int((pr.qtc_original_ms < QTC_MIN_MS).sum())
    if not np.allclose(pr.qtc_original_ms.clip(QTC_MIN_MS, QTC_MAX_MS) / QTC_UNIT_MS, pr.qtc_per_10ms):
        raise ValueError("qtc_per_10ms is not the clipped QTc")
    lowest = min(SITES, key=lambda s: fv["fits"][s]["hr"])
    snapshot = set(pr.clinvar_snapshot_utc.astype(str).str[:10])
    if len(snapshot) != 1:
        raise ValueError("the primary cohort must use one ClinVar snapshot")

    values = dict(
        format=FORMAT, release=RELEASE, synthetic=synthetic_mode(),
        description="Every number printed in the display items of the release (tables, figures, legends and "
                    "notes). Hazard ratios are per 10 percentage points of peak tail current loss unless a model "
                    "term says otherwise. Written by step 11b (models/display_values.py).",
        fits={k: fv["fits"][k] for k in DISPLAYED_FITS},
        interaction=dict(reported=tests["interaction_site_covariate"],
                         sensitivity_site_stratified=tests["interaction_site_stratified"]),
        assays=fv["assays"],
        flow=fv["flow"],
        models=records,
        tests=dict(primary_lr=tests["primary_lr"], multivariable_lr=tests["multivariable_lr"]),
        discrimination=discrimination,
        multivariable=multivariable,
        kaplan_meier=km,
        qtc_subgroups=qtc,
        tables=dict(table1=table1(el, pr), table2=dict(qtc_above_max=n_hi, qtc_below_min=n_lo,
                                                       qtc_limits_ms=[QTC_MIN_MS, QTC_MAX_MS]),
                    table_s1=table_s1(el, pr), table_s2=s2, table_s3=table_s3()),
        legend_counts=dict(
            japan=dict(registry=japan["in_scope"], documented_start=japan["documented_start"],
                       followed=japan["followup"]),
            imputation=imputation_counts(fv),
            specialist_extra_france=specialist_france - fv["fits"]["france"]["n"],
            lowest_site=lowest,
            clinvar_other_labels=sorted(k for k, v in s2["classes"].items() if v["plp"] == 0),
        ),
        definitions=dict(pore_residues=[PORE_FIRST_RESIDUE, PORE_LAST_RESIDUE],
                         km_display_horizon_years=KM_DISPLAY_HORIZON_YEARS,
                         km_display_times_years=list(KM_DISPLAY_TIMES_YEARS),
                         recent_usa_qtc_max_lag_days=USA_RECENT_QTC_MAX_LAG_DAYS,
                         clinvar_snapshot_date=snapshot.pop()),
        text_values=text_values(fv),
        checks=dict(step11_max_rel_diff=step11_max_rel),
    )
    OUT.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=fd.RELEASE, prefix=".display-values-") as tmp:
        table, rsum = r_verification(records, used, Path(tmp))
    values["r_verification"] = rsum
    terms = pd.DataFrame([dict(model=name, term=t, n=rec["n"], events=rec["events"], variants=rec["variants"],
                               strata=rec["strata"] or "", entry=rec["entry"] or "", log_likelihood=rec["log_likelihood"],
                               concordance=rec["concordance"], **c)
                          for name, rec in records.items() for t, c in rec["coefficients"].items()])
    table.to_csv(R_VERIFICATION, index=False)
    terms.to_csv(MODEL_TERMS, index=False)
    grid.to_csv(KM_GRID, index=False)
    DISPLAY_VALUES.write_text(json.dumps(values, indent=1, ensure_ascii=False, allow_nan=False) + "\n")
    write_manifest(rsum)
    print(f"display values: {len(records)} models, R verification of {rsum['terms']} terms "
          f"(max relative difference {rsum['max_rel_diff']:.2e})")


def text_values(fv: dict) -> dict:
    """Numbers quoted in the article text that no display item prints: the proportional-hazards (Schoenfeld residual)
    tests of the three terms of the primary model (the global test is not quoted), as computed by step 11 (r/figure_values.R, survival::cox.zph with its default
    Kaplan-Meier time transform)."""
    zph = fv["r_verification"]["cox_zph_primary"]
    return dict(proportional_hazards_primary=dict(
        model="primary", method="Schoenfeld residuals, survival::cox.zph (transform 'km'); step 11",
        **{k: float(zph[k]) for k in ("sex_numeric_p", "qtc_per_10ms_p", "peak_tail_p")}))


def software_versions() -> dict:
    """Versions of the software that computed the persisted values."""
    import matplotlib
    return dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
                lifelines=lifelines.__version__, matplotlib=matplotlib.__version__, platform=sys.platform)


def write_manifest(r_summary: dict) -> None:
    """manifest.json of figure_data/: SHA-256 and description of every file, software versions, inputs."""
    files = {}
    for path in sorted(OUT.iterdir()):
        if path.is_file() and path.name != MANIFEST.name:
            files[path.name] = dict(sha256=fd.extra.sha(path), description=DESCRIPTIONS.get(path.name, ""))
    inputs = {str(p.relative_to(ROOT)): fd.extra.sha(p) for p in (
        fd.CSV, fd.INVENTORY, fd.SPECIALIST, fd.RELEASE / "summary.json",
        fd.RELEASE / "discrimination/delta_c_primary.csv", fd.RELEASE / "qtc_imputation/qtc_mi_models.csv",
        fd.RELEASE / "qtc_imputation/qtc_mi_sources.csv",
        fd.RELEASE / "exploratory_heldout_sites/heldout_site_concordance.csv",
        fd.RELEASE / "exploratory_heldout_sites/summary.json")}
    MANIFEST.write_text(json.dumps(dict(
        format="kcnh2-run-manifest/1", step="11b", release=RELEASE, synthetic=synthetic_mode(), files=files,
        inputs=inputs, software=dict(**software_versions(), r=r_summary["r"], survival=r_summary["survival"]),
        constants_file_sha256=fd.extra.sha(ROOT / "config/analysis.yaml"),
    ), indent=1) + "\n")


if __name__ == "__main__":
    main()
