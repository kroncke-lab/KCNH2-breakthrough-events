"""Step 11: every estimate drawn in the figures of release 2.13.

Fits the models drawn in the figures (sites, assays, sensitivity analyses), the site interaction tests, the QTc
imputation and the bootstraps, runs the R checks of r/figure_values.R (refits, cox.zph, concordance, bootstrap
intervals) and writes figure_values.json with the Kaplan-Meier tables to results/documented_treatment_v2.13/figure_data/.
Step 11b (models/display_values.py) then gathers every printed number, refits every displayed model in R and writes
the files the display renderers read.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
import numpy as np
import pandas as pd
from scipy.stats import chi2

from kcnh2_breakthrough.rules.record_corrections import tables
from kcnh2_breakthrough.models import documented_treatment as models
from kcnh2_breakthrough import inputs
from kcnh2_breakthrough import runtime
from kcnh2_breakthrough.models import specifications
from kcnh2_breakthrough.models import documented_treatment_resampling as extra

from kcnh2_breakthrough.paths import REPO as ROOT
from kcnh2_breakthrough.config import (
    BOOTSTRAP_DRAWS, COX_PRECISION, IMPUTATIONS, MIN_SUCCESSFUL_DRAWS_DISCRIMINATION,
    MIN_SUCCESSFUL_DRAWS_INTERACTION, NUMERIC_IDENTITY_TOLERANCE, PEAK_TAIL_RAW_PER_10PCT, PORE_FIRST_RESIDUE,
    PORE_LAST_RESIDUE, RELEASE_REPRODUCTION_RTOL, R_PARITY_HR_RTOL, R_PARITY_ROBUST_CI_RTOL,
    R_PARITY_RTOL, SEED_HELDOUT_BOOTSTRAP, USA_RECENT_QTC_MAX_LAG_DAYS,
)
RELEASE = ROOT / "results/documented_treatment_v2.13"
CSV = RELEASE / "combined_analysis.csv"
INVENTORY = RELEASE / "source_eligibility.csv"
SPECIALIST = ROOT / "results/documented_treatment_v2.12/upstream/primary_age_inputs.csv"
OUT = RELEASE / "figure_data"
R_PROGRAM = ROOT / "r/figure_values.R"
BASE, PRIMARY = models.BASE, models.PRIMARY
SITES = models.SITES
KM_FILES = ("km_summary.json", "km_survival.csv", "km_groups.csv", "km_risk_table.csv", "km_logrank.csv")
HELDOUT_BOOT_SEED = SEED_HELDOUT_BOOTSTRAP


def load():
    # The Japanese last-follow-up column mixes original spreadsheet text and missing cells.
    # Preserve its CSV spelling so the shared stages can verify the exact archived input.
    """Read the release 2.13 analysis dataset and check that it round-trips byte for byte and that keys, durations,
    events and the exposure scale are valid.
    """
    d = pd.read_csv(CSV, low_memory=False, float_precision="round_trip", dtype={"age_at_last_fu": str})
    if extra.frame_sha(d) != extra.sha(CSV):
        raise ValueError("Figure inputs did not round-trip to the v2.13 source")
    if not d.key.is_unique or not d.duration.gt(0).all() or not d.event.isin([0, 1]).all():
        raise ValueError("Invalid key, duration, or event indicator in v2.13 combined_analysis.csv")
    if not (d.peak_tail.notna().all() and d.sex_numeric.notna().all()):
        raise ValueError("Unexpected missing peak_tail or sex_numeric in v2.13 combined_analysis.csv")
    if not np.allclose(d.peak_tail, d.peak_tail_raw / PEAK_TAIL_RAW_PER_10PCT):
        raise ValueError("peak_tail and peak_tail_raw are out of sync")
    return d


def add_pore_flag(frame: pd.DataFrame) -> pd.DataFrame:
    """Pore region = KCNH2 residues 550-650 (Moss et al., Circulation 2002;105:794-9); see specifications.py."""
    return specifications.add_pore_flag(frame, PORE_FIRST_RESIDUE, PORE_LAST_RESIDUE)


def _pairs(t, e, lp):
    t, e, lp = map(np.asarray, (t, e, lp))
    conc = comp = 0.0
    for i in np.where(e == 1)[0]:
        j = (t > t[i]) | ((t == t[i]) & (e == 0))
        comp += j.sum()
        conc += (lp[i] > lp[j]).sum() + 0.5 * (lp[i] == lp[j]).sum()
    return conc, comp


def heldout_sites_fixed(p: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Leave-one-site-out discrimination with fixed-model within-site variant bootstrap (Table S3)."""
    models_spec = {"base": BASE, "current": PRIMARY}
    lp = {k: np.zeros(len(p)) for k in models_spec}
    rows = []
    for s in sorted(p.cohort.unique()):
        tr, te = p.cohort.ne(s), p.cohort.eq(s)
        for k, cols in models_spec.items():
            c = CoxPHFitter().fit(p.loc[tr, ["duration", "event"] + cols], "duration", "event",
                                  fit_options={"precision": COX_PRECISION})
            lp[k][te.values] = c.predict_log_partial_hazard(p.loc[te, cols]).values
        r = dict(site=s, n=int(te.sum()), events=int(p.loc[te, "event"].sum()))
        for k in models_spec:
            cc, cm = _pairs(p.loc[te, "duration"], p.loc[te, "event"], lp[k][te.values])
            r[f"c_{k}"] = cc / cm
            assert abs(r[f"c_{k}"] - concordance_index(p.loc[te, "duration"], -lp[k][te.values], p.loc[te, "event"])) < NUMERIC_IDENTITY_TOLERANCE
        r["gain"] = r["c_current"] - r["c_base"]
        rows.append(r)

    def pooled(idx):
        out = {}
        for k in models_spec:
            cc = cm = 0.0
            for s in p.cohort.unique():
                q = idx[p.cohort.values[idx] == s]
                a, b = _pairs(p.duration.values[q], p.event.values[q], lp[k][q])
                cc += a; cm += b
            out[k] = cc / cm
        return out

    pc = pooled(np.arange(len(p)))
    rng = np.random.default_rng(HELDOUT_BOOT_SEED)
    var_rows = {s: {v: np.where((p.cohort == s) & (p.variant_id == v))[0]
                    for v in p.loc[p.cohort == s, "variant_id"].unique()}
                for s in p.cohort.unique()}
    g_fixed = []
    for _ in range(BOOTSTRAP_DRAWS):
        idx = np.concatenate([np.concatenate([vr[v] for v in rng.choice(list(vr), len(vr))]) for vr in var_rows.values()])
        b = pooled(idx)
        g_fixed.append(b["current"] - b["base"])
    pooled_row = dict(
        site="pooled within-site", n=len(p), events=int(p.event.sum()),
        c_base=pc["base"], c_current=pc["current"], gain=pc["current"] - pc["base"],
        gain_lo=float(np.percentile(g_fixed, 2.5)), gain_hi=float(np.percentile(g_fixed, 97.5)),
    )
    rows.append(pooled_row)
    return pd.DataFrame(rows), pooled_row


def run_r_verification_and_bootstraps(csv_path: Path, stage_dir: Path) -> dict:
    """Run r/figure_values.R: independent survival::coxph refits, cox.zph, left-truncated concordance and the
    variant-cluster bootstraps (primary C-index, site interaction, refitted held-out sites). Seeds, draws and
    convergence settings are read by the R program from config/analysis.yaml."""
    r_out = stage_dir / "r_results.json"
    boot_prim_csv = stage_dir / "bootstrap_primary.csv"
    subprocess.run([runtime.require_rscript(), "--vanilla", str(R_PROGRAM), str(csv_path), str(r_out),
                    str(boot_prim_csv)], check=True)
    return json.loads(r_out.read_text())


def estimates(d: pd.DataFrame):
    """Fit every model whose estimate is drawn in the figures: all sites and each site, leave-one-site-out, assay
    comparison, pore-region term, site interaction tests and diagnostics (ANALYSIS_RULES.md, Primary model,
    Heterogeneity across sites, Assay comparison, Sensitivity analyses).
    """
    main = d[d.included_primary].copy().reset_index(drop=True)
    common = d[d.included_common].copy().reset_index(drop=True)
    fits = {}

    def add(name, sample, predictors=PRIMARY, *, strata=None, entry=None, term="peak_tail"):
        m, s, _ = models.fit(sample, predictors, strata=strata, entry=entry)
        m_rob, _, _ = models.fit(sample, predictors, strata=strata, robust=True, entry=entry)
        # Note: read robust CI from m_rob.summary (never variance_matrix_, which lifelines leaves unclustered).
        rob = models.hr(m_rob, term)
        fits[name] = dict(
            n=len(s), events=int(s.event.sum()), variants=int(s.variant_id.nunique()),
            **models.hr(m, term),
            robust_lower=rob["lower"], robust_upper=rob["upper"], robust_p=rob["p"],
        )
        return m

    add("All sites", main)
    fits["primary_robust"] = dict(
        n=fits["All sites"]["n"], events=fits["All sites"]["events"], variants=fits["All sites"]["variants"],
        hr=fits["All sites"]["hr"], lower=fits["All sites"]["robust_lower"],
        upper=fits["All sites"]["robust_upper"], p=fits["All sites"]["robust_p"],
        robust_lower=fits["All sites"]["robust_lower"], robust_upper=fits["All sites"]["robust_upper"],
        robust_p=fits["All sites"]["robust_p"],
    )
    release_primary = json.loads((RELEASE / "summary.json").read_text())["primary"]
    np.testing.assert_allclose([fits["All sites"][k] for k in ("hr", "lower", "upper")],
                               [release_primary[k] for k in ("hr", "lower", "upper")], rtol=RELEASE_REPRODUCTION_RTOL)
    assert (len(main), int(main.event.sum())) == (release_primary["patients"], release_primary["events"])

    for site in SITES:
        add(site, main[main.cohort.eq(site)])
        add("omit_" + site, main[main.cohort.ne(site)])
    add("europe", main[main.cohort.isin(["france", "italy"])])
    add("age", main, PRIMARY + ["age_per_10y"])
    add("by_site", main, strata="cohort")
    add("by_sex", main, ["qtc_per_10ms", "peak_tail"], strata="sex_numeric")
    add("attained_age", main.assign(duration=main.duration + main.entry_age), strata="cohort", entry="entry_age")
    add("bb_clock_delayed", main.assign(duration=main.duration + main.treatment_clock_entry),
        strata="cohort", entry="treatment_clock_entry")
    add("recent", main[main.cohort.ne("usa") | (main.qtc_on_prescription & main.qtc_lag_days.le(USA_RECENT_QTC_MAX_LAG_DAYS))])
    add("ignore_stops", main.assign(duration=main.duration_ignore_stops, event=main.event_ignore_stops))

    # Pore-region adjustment (KCNH2 residues 550-650)
    main_pore = add_pore_flag(main)
    m_pore = add("pore", main_pore, PRIMARY + ["pore"])
    m_pore_nocur, _, _ = models.fit(main_pore, BASE + ["pore"])
    lr_pore = float(max(0.0, 2 * (m_pore.log_likelihood_ - m_pore_nocur.log_likelihood_)))
    pore_row = dict(
        model="sex + QTc + pore + current", n=len(main_pore), events=int(main_pore.event.sum()),
        pore_patients=int(main_pore.pore.sum()), pore_events=int(main_pore.loc[main_pore.pore.eq(1), "event"].sum()),
        pore_variants=int(main_pore.loc[main_pore.pore.eq(1), "variant_id"].nunique()),
        hr_current=fits["pore"]["hr"], lo_current=fits["pore"]["lower"], hi_current=fits["pore"]["upper"],
        robust_lo_current=fits["pore"]["robust_lower"], robust_hi_current=fits["pore"]["robust_upper"],
        hr_pore=float(m_pore.summary.loc["pore", "exp(coef)"]),
        lo_pore=float(m_pore.summary.loc["pore", "exp(coef) lower 95%"]),
        hi_pore=float(m_pore.summary.loc["pore", "exp(coef) upper 95%"]),
        lr_current_beyond_pore=lr_pore, p_lr=float(chi2.sf(lr_pore, 1)),
        hr_current_primary=fits["All sites"]["hr"], input_sha256=extra.sha(CSV),
    )

    # Earlier specialist-care definition reapplied to Bichat v2.12 + Nov Japan sources
    prior = pd.read_csv(SPECIALIST)
    spec = pd.concat([prior[prior.cohort.ne("japan")], main[main.cohort.eq("japan")]], ignore_index=True)
    assert spec.key.is_unique
    add("specialist", spec)

    two = main[main.cohort.isin(["usa", "italy"])]
    add("prior_base", two, strata="cohort")
    add("prior_adj", two, PRIMARY + ["prior_event_any"], strata="cohort")
    add("clinvar", main, PRIMARY + ["clinvar_binary"])
    add("plp", main[main.clinvar_binary.eq(1)])
    add("other", main[main.clinvar_binary.eq(0)])

    # Common-assay comparison (395/46)
    joint = add("current_joint", common, PRIMARY + ["traff_score"])
    joint_rob, _, _ = models.fit(common, PRIMARY + ["traff_score"], robust=True)
    traff_rob = models.hr(joint_rob, "traff_score")
    fits["trafficking_joint"] = dict(
        n=len(common), events=int(common.event.sum()), variants=int(common.variant_id.nunique()),
        **models.hr(joint, "traff_score"),
        robust_lower=traff_rob["lower"], robust_upper=traff_rob["upper"], robust_p=traff_rob["p"],
    )
    current = add("current_separate", common)
    trafficking = add("trafficking_separate", common, BASE + ["traff_score"], term="traff_score")
    base_common = models.fit(common, BASE)[0]
    comparison = {}
    for label, reduced, separate in [("current", trafficking, current), ("trafficking", current, trafficking)]:
        comparison[label] = dict(lr_p=float(chi2.sf(2 * (joint.log_likelihood_ - reduced.log_likelihood_), 1)),
                                 gain=float(separate.concordance_index_ - base_common.concordance_index_))

    # Site-by-current interaction. Reported test: likelihood ratio with site as a covariate. Sensitivity analyses:
    # the same test with the baseline hazard stratified by site (all sites; without Japan), and the R bootstrap Wald test.
    def strat_inter_lr(frame: pd.DataFrame) -> dict:
        s = frame.copy().reset_index(drop=True)
        dummies = pd.get_dummies(s.cohort, prefix="site", drop_first=True, dtype=float)
        terms = dummies.mul(s.peak_tail, axis=0).add_suffix("_current")
        expanded = pd.concat([s, terms], axis=1)
        red = models.fit(expanded, PRIMARY, strata="cohort")[0]
        full = models.fit(expanded, PRIMARY + list(terms), strata="cohort")[0]
        lr = float(max(0.0, 2 * (full.log_likelihood_ - red.log_likelihood_)))
        df = len(terms.columns)
        return dict(chi2=lr, df=df, p=float(chi2.sf(lr, df)))

    sites_dum = pd.get_dummies(main.cohort, prefix="site", drop_first=True, dtype=float)
    terms_leg = sites_dum.mul(main.peak_tail, axis=0).add_suffix("_current")
    exp_leg = pd.concat([main, sites_dum, terms_leg], axis=1)
    red_leg = models.fit(exp_leg, PRIMARY + list(sites_dum))[0]
    full_leg = models.fit(exp_leg, PRIMARY + list(sites_dum) + list(terms_leg))[0]
    lr_leg = float(max(0.0, 2 * (full_leg.log_likelihood_ - red_leg.log_likelihood_)))
    stratified_all = strat_inter_lr(main)
    stratified_without_japan = strat_inter_lr(main[main.cohort.ne("japan")])
    interaction = dict(
        primary_lr_site_covariate=dict(chi2=lr_leg, df=len(terms_leg.columns), p=float(chi2.sf(lr_leg, len(terms_leg.columns)))),
        sensitivity_lr_site_stratified=stratified_all,
        sensitivity_lr_site_stratified_without_japan=stratified_without_japan,
    )

    # Diagnostic checks (duplicated Japan registry number sensitivity & age+site-stratified C-index gain)
    dup = tables().JAPAN_DUPLICATE_SENSITIVITY   # private registry: one copy / both copies
    m_drop_one = models.fit(main[~main.key.isin(dup["drop_one"])], PRIMARY)[0]
    m_dropboth = models.fit(main[~main.key.isin(dup["drop_both"])], PRIMARY)[0]
    m_as_base = models.fit(main, BASE + ["age_per_10y"], strata="cohort")[0]
    m_as_full = models.fit(main, PRIMARY + ["age_per_10y"], strata="cohort")[0]
    diagnostics = dict(
        japan_duplicate_drop_one=dict(n=len(main) - 1, **models.hr(m_drop_one, "peak_tail")),
        japan_duplicate_drop_both=dict(n=len(main) - 2, **models.hr(m_dropboth, "peak_tail")),
        age_site_stratified_delta_c=dict(
            c_base=float(m_as_base.concordance_index_),
            c_full=float(m_as_full.concordance_index_),
            delta_c=float(m_as_full.concordance_index_ - m_as_base.concordance_index_),
        ),
    )
    return fits, comparison, interaction, pore_row, diagnostics


def main():
    """Step 11: compute the estimates, imputation, bootstraps and R checks and write figure_values.json and the Kaplan-
    Meier tables.
    """
    inputs.verify(["mayo_workbook"])   # raw input pin is checked here; the renderers use the aggregate files only
    d = load()
    main_df = d[d.included_primary].copy().reset_index(drop=True)
    OUT.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=RELEASE, prefix=".figure-data-") as tmp:
        stage = Path(tmp)
        (stage / CSV.name).symlink_to(CSV)
        with ProcessPoolExecutor(max_workers=6) as pool:
            mi_task = pool.submit(extra.stage_imputation, d, IMPUTATIONS, stage)
            common_boot_tasks = [pool.submit(extra.stage_bootstrap, d, i, 4, BOOTSTRAP_DRAWS, stage) for i in range(4)]
            r_task = pool.submit(run_r_verification_and_bootstraps, CSV, stage)
            models.stage_km(d, out=stage)
            fits, comparison, interaction, pore_row, diagnostics = estimates(d)
            heldout_df, pooled_ho = heldout_sites_fixed(main_df)
            mi_task.result()
            for task in common_boot_tasks:
                task.result()
            r_res = r_task.result()

        # Verify Python vs R HR & interaction parity (5e-5 accommodates Efron Newton-Raphson precision on 11-event Japan fit)
        for name, r_hr in r_res["hrs"].items():
            np.testing.assert_allclose(fits[name]["hr"], r_hr, rtol=R_PARITY_HR_RTOL, err_msg=f"R parity mismatch on {name}")
        np.testing.assert_allclose(interaction["sensitivity_lr_site_stratified"]["chi2"], r_res["strat_inter"]["chi2"], rtol=R_PARITY_RTOL)
        np.testing.assert_allclose(fits["usa"]["robust_lower"], r_res["usa_robust"]["lower"], rtol=R_PARITY_ROBUST_CI_RTOL)
        np.testing.assert_allclose(fits["usa"]["robust_upper"], r_res["usa_robust"]["upper"], rtol=R_PARITY_ROBUST_CI_RTOL)
        assert r_res["primary_boot"]["successful"] >= MIN_SUCCESSFUL_DRAWS_DISCRIMINATION
        assert r_res["interaction_boot"]["successful"] >= MIN_SUCCESSFUL_DRAWS_INTERACTION
        assert r_res["heldout_refit_boot"]["successful"] >= MIN_SUCCESSFUL_DRAWS_INTERACTION

        interaction["sensitivity_bootstrap_wald_site_stratified"] = r_res["interaction_boot"]
        primary_disc = dict(
            n=len(main_df), events=int(main_df.event.sum()), variants=int(main_df.variant_id.nunique()),
            **r_res["primary_boot"], input_sha256=extra.sha(CSV),
        )
        # Attach refitted global variant-cluster CI to held-out-site pooled row & metadata
        refit_lo, refit_hi = r_res["heldout_refit_boot"]["refit_ci"]
        heldout_df["refit_gain_lo"] = np.nan
        heldout_df["refit_gain_hi"] = np.nan
        heldout_df.loc[heldout_df.site.eq("pooled within-site"), ["refit_gain_lo", "refit_gain_hi"]] = [refit_lo, refit_hi]
        heldout_meta = dict(
            spec="2.13", status="Table S3", seed=HELDOUT_BOOT_SEED,
            fixed_draws=BOOTSTRAP_DRAWS, refit_draws_attempted=r_res["heldout_refit_boot"]["attempted"],
            refit_draws_successful=r_res["heldout_refit_boot"]["successful"],
            pooled_gain=pooled_ho["gain"],
            fixed_ci=[pooled_ho["gain_lo"], pooled_ho["gain_hi"]],
            refit_ci=[refit_lo, refit_hi],
            input_sha256=extra.sha(CSV),
        )
        r_verification = dict(
            attained_age_concordance=r_res["attained_age_concordance"],
            cox_zph_primary=r_res["cox_zph_primary"],
            cox_zph_by_site=r_res["cox_zph_by_site"],
            hr_parity_verified=True,
        )

        # Persisted QTc multiple imputation results (all sites, site-stratified, Japan, non-Japan)
        imputed = pd.read_csv(stage / "qtc_imputation/qtc_mi_models.csv")
        assert imputed.input_sha256.eq(extra.sha(CSV)).all()
        for fit_key, model_id in [
            ("imputed", "mi_all"),
            ("imputed_stratified", "mi_all_stratified"),
            ("imputed_japan", "mi_japan"),
            ("imputed_without_japan", "mi_without_japan"),
        ]:
            row = imputed.query("model_id == @model_id and covariate == 'peak_tail'").iloc[0]
            fits[fit_key] = {k: float(row[k]) for k in ("hr", "lower", "upper", "p")}
            fits[fit_key].update(n=int(row.n), events=int(row.events), missing=int(row.qtc_imputed))

        # Common-assay 1,000-draw variant-cluster bootstrap
        chunks = sorted((stage / "discrimination").glob("bootstrap_common_chunk*.csv"))
        boot = pd.concat([pd.read_csv(path) for path in chunks], ignore_index=True).sort_values("draw")
        assert set(boot.draw) == set(range(BOOTSTRAP_DRAWS)) and len(boot) == BOOTSTRAP_DRAWS and boot.input_sha256.eq(extra.sha(CSV)).all()
        ok = boot[boot.ok]
        assert len(ok) >= MIN_SUCCESSFUL_DRAWS_DISCRIMINATION
        for name, col in [("current", "peak_tail"), ("trafficking", "traff_score")]:
            comparison[name]["gain_ci"] = (ok[f"c_boot_{col}"] - ok.c_boot_base).quantile([.025, .975]).tolist()
        diff = ok.c_boot_peak_tail - ok.c_boot_traff_score
        comparison["difference"] = dict(
            gain=comparison["current"]["gain"] - comparison["trafficking"]["gain"],
            gain_ci=diff.quantile([.025, .975]).tolist(),
            p=float(min(1, 2 * min((diff <= 0).mean(), (diff >= 0).mean()))),
            successful=len(ok), attempted=len(boot),
        )

        inv = pd.read_csv(INVENTORY, low_memory=False)
        flow = []
        for site in SITES:
            src = inv[inv.cohort.eq(site) & inv.in_scope]
            follow = d[d.cohort.eq(site)]
            main_site = follow[follow.included_primary]
            flow.append(dict(site=site, registry=len(src), followed=len(follow), events=int(follow.event.sum()),
                             primary=len(main_site), primary_events=int(main_site.event.sum()),
                             qtc_missing=int(follow.qtc_per_10ms.isna().sum())))

        # Persist QTc MI, discrimination, pore, and held-out-site outputs cleanly under v2.13 release
        mi_dest = RELEASE / "qtc_imputation"
        mi_dest.mkdir(exist_ok=True)
        for name in ("qtc_mi_models.csv", "qtc_mi_sources.csv"):
            (stage / "qtc_imputation" / name).replace(mi_dest / name)
        disc_dest = RELEASE / "discrimination"
        disc_dest.mkdir(exist_ok=True)
        boot.to_csv(disc_dest / "bootstrap_common.csv", index=False)
        (stage / "bootstrap_primary.csv").replace(disc_dest / "bootstrap_primary.csv")
        pd.DataFrame([primary_disc]).to_csv(disc_dest / "delta_c_primary.csv", index=False)
        pd.DataFrame([pore_row]).to_csv(RELEASE / "pore_adjustment.csv", index=False)
        ho_dest = RELEASE / "exploratory_heldout_sites"
        ho_dest.mkdir(exist_ok=True)
        heldout_df.round(6).to_csv(ho_dest / "heldout_site_concordance.csv", index=False)
        (ho_dest / "summary.json").write_text(json.dumps(heldout_meta, indent=2) + "\n")

        summary = dict(
            spec="2.13",
            fits=fits,
            interaction_p_primary=interaction["primary_lr_site_covariate"]["p"],
            interaction=interaction,
            primary_discrimination=primary_disc,
            heldout_sites=heldout_meta,
            assays=comparison,
            flow=flow,
            r_verification=r_verification,
            diagnostics=diagnostics,
            # Results files by path; the raw site workbook by its input key (its file name stays private).
            sources={**{str(p.relative_to(ROOT)): extra.sha(p) for p in (CSV, INVENTORY, SPECIALIST, RELEASE / "summary.json")},
                     "mayo_workbook": extra.sha(extra.MAYO)},
            private_configuration_sha256=inputs.private_configuration(),
            km_sha256={name: extra.sha(stage / name) for name in KM_FILES},
        )
        (stage / "figure_values.json").write_text(json.dumps(summary, indent=2) + "\n")
        for name in (*KM_FILES, "figure_values.json"):
            (stage / name).replace(OUT / name)
    print(f"Saved v2.13 figure estimates, MI, bootstraps, pore, held-out CV, and R checks in {RELEASE}")


if __name__ == "__main__":
    main()
