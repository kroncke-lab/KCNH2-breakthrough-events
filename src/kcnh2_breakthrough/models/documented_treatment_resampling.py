"""Stages of the documented-treatment analysis run separately: QTc multiple imputation, the common-assay
variant-cluster bootstrap and the final assembly. Imported by models/documented_treatment.py; never run on its own."""
from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, NelsonAalenFitter
from lifelines.utils import concordance_index
from lifelines.utils.concordance import _concordance_ratio, _concordance_summary_statistics

from kcnh2_breakthrough import inputs
from kcnh2_breakthrough import verification

from kcnh2_breakthrough.rules.qtc import ECG_SLOTS
from kcnh2_breakthrough.rules.record_corrections import tables
from kcnh2_breakthrough.paths import REPO as ROOT
from kcnh2_breakthrough.config import (
    BOOTSTRAP_DRAWS, COX_PRECISION, IMPUTATIONS, MIN_SUCCESSFUL_DRAWS_DISCRIMINATION,
    NUMERIC_IDENTITY_TOLERANCE, QTC_IMPLAUSIBLE_ABOVE_MS, SEED_DISCRIMINATION_BOOTSTRAP, SEED_IMPUTATION,
    UNSTABLE_DRAW_MAX_SE
)
OUT = ROOT / "results/documented_treatment_v2.11"
SRC = ROOT / "results/specialist_care_v2.10"
MAYO = inputs.path("mayo_workbook", verify=False)
T, E = "duration", "event"
BASE = ["sex_numeric", "qtc_per_10ms"]
PRIMARY = BASE + ["peak_tail"]
MI_SEED = SEED_IMPUTATION
BOOT_SEED = SEED_DISCRIMINATION_BOOTSTRAP


def module(path, name):
    """Load a Python file as a module under a separate name."""
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sha(path):
    """SHA-256 of a file."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def frame_sha(d):
    """Hash of the frame as stage_models writes it (same to_csv call), so it equals sha(combined_analysis.csv) only
    when that file is current. The bootstrap, imputation and assembly stages fit this frame, so they record this hash
    and refuse to run when the saved file disagrees (a chunk could otherwise carry a stale hash)."""
    return hashlib.sha256(d.to_csv(index=False).encode("utf-8")).hexdigest()


def current_provenance(d, out=OUT):
    """SHA-256 of the analysis frame; stop if the saved combined_analysis.csv of this release is missing or differs
    from it.
    """
    prov = frame_sha(d)
    saved = out / "combined_analysis.csv"
    assert saved.exists() and sha(saved) == prov, "combined_analysis.csv is missing or stale: run the models stage first"
    return prov


# ------------------------------------------------------------------ Mayo ECG timeline relative to the v2.11 entry
def mayo_auxiliary(usa):
    """First usable ECG after the treatment entry (never after the event or last follow-up), and whether the entry QTc
    predates the documented course while that later ECG is on treatment."""
    usa_dates = tables().USA_DATE_CORRECTIONS
    raw = pd.read_excel(MAYO, sheet_name="Indel and Missense KCNH2")
    raw.columns = [str(c).strip() for c in raw.columns]
    raw = raw.set_index("MAYOID", drop=False)
    rows = []
    for _, u in usa.iterrows():
        r = raw.loc[u.patient_id]

        def date(col):
            value = r.get(col)
            fix = usa_dates.get((u.patient_id, re.sub(r"[^a-z0-9]+", "_", col.lower()).strip("_")))
            if fix:
                value = fix[1]
            return pd.to_datetime(value, errors="coerce")

        entry, last, course = pd.Timestamp(u.entry), date("Last Date Mayo Followup"), pd.Timestamp(u.course_start)
        event = pd.Timestamp(u.event_date) if u[E] == 1 else pd.NaT
        ecgs = []
        for s in ECG_SLOTS:
            d, q = date(f"{s} QTc Date"), pd.to_numeric(r.get(f"{s} QTc"), errors="coerce")
            if pd.notna(d) and pd.notna(q) and q <= QTC_IMPLAUSIBLE_ABOVE_MS:
                ecgs.append((d, float(q)))
        ecgs.sort()
        pre_entry = [e for e in ecgs if e[0] <= entry]
        cur = pre_entry[-1] if pre_entry else None
        assert (cur is None and pd.isna(u.qtc_original_ms)) or (cur is not None and np.isclose(cur[1], u.qtc_original_ms)), u.patient_id
        exit_ = pd.Timestamp(u.exit)                       # first event, documented stop of therapy or last follow-up
        assert pd.notna(exit_) and exit_ <= last
        usable = lambda d: d < event if pd.notna(event) else d <= exit_
        post = [e for e in ecgs if e[0] > entry and usable(e[0])]
        post1 = post[0] if post else None
        rows.append(dict(patient_id=u.patient_id, mayo_post1_raw=post1[1] if post1 else np.nan,
                         bb_between=bool(post1 is not None and cur is not None and cur[0] <= course < post1[0]) or
                                    bool(post1 is not None and cur is None and post1[0] > course)))
    return pd.DataFrame(rows)


def stage_imputation(d, m_draws=IMPUTATIONS, out=OUT):
    """Imputation stage: impute missing QTc 100 times and pool the Cox estimates with Rubin's rules (ANALYSIS_RULES.md,
    Missing data and QTc imputation).
    """
    Q = module(ROOT / "src/kcnh2_breakthrough/models/qtc_imputation.py", "qtc_imputation_core")
    current_provenance(d, out)
    P = d.copy().reset_index(drop=True)
    P["an"] = P.sex_numeric.notna() & P.peak_tail.notna()
    P["cc"] = P.included_primary
    P["site"] = P.cohort
    P["qtc_current"] = P.qtc_per_10ms * 10
    non, usa = P.cohort.ne("usa"), P.cohort.eq("usa")
    assert Q.close(Q.clean(P.loc[non, "qtc_onbb"]), P.loc[non, "qtc_current"])       # non-Mayo target = on-treatment QTc
    P["y_nonmayo"] = np.where(non, Q.clean(P.qtc_onbb), np.nan)
    P["aux_nonmayo"] = np.where(non, Q.clean(P.qtc_baseline), np.nan)             # pre-treatment QTc where recorded
    aux = mayo_auxiliary(P[usa])
    P = P.merge(aux, on="patient_id", how="left")
    P["bb_between"] = P.bb_between.fillna(False).astype(bool)
    P["y_mayo_entry"] = np.where(usa, P.qtc_current, np.nan)
    P["aux_mayo_entry"] = np.where(usa, Q.clean(P.mayo_post1_raw), np.nan)
    P["age_nonmayo"] = P.entry_age
    P["age_mayo_entry"] = P.entry_age
    P["obs_A"] = P.qtc_current
    drug = P.bb_agent_at_start.astype(str).str.lower()
    known = ~drug.eq("unnamed beta-blocker")
    P["nonselective_bb"] = np.where(known, drug.isin(["nadolol", "propranolol"]).astype(float), 0.0)
    P["bb_unknown"] = (~known).astype(float)
    an = P[P.an]
    P["H"] = NelsonAalenFitter().fit(an[T], an[E]).cumulative_hazard_at_times(P[T]).to_numpy()
    P["src_A"] = np.select([P.obs_A.notna(), non & P.aux_nonmayo.notna(), non, usa & P.aux_mayo_entry.notna()],
                           ["observed", "S1", "S2", "S3"], "S4")
    S = P[P.an].reset_index(drop=True)
    extra = {"nonmayo": ("nonselective_bb", "bb_unknown"), "mayo_entry": ()}
    models = {}
    for name, (kind, aux_flag) in Q.SUBMODELS.items():
        if kind == "mayo_onbb":
            continue
        tr = Q.submodel_rows(S, name)
        models[name] = (kind, aux_flag, Q.Linear(Q.design(S[tr], kind, aux_flag, ("peak_tail",), True, extra[kind]), S.loc[tr, f"y_{kind}"]))
    A = np.tile(S.obs_A.to_numpy(float), (m_draws, 1))
    for m, ss in enumerate(np.random.SeedSequence(MI_SEED).spawn(m_draws)):
        rng = np.random.default_rng(ss)
        for name, (kind, aux_flag, model) in models.items():
            need = S.src_A.eq(name).to_numpy()
            if need.any():
                A[m, need] = model.impute(Q.design(S[need], kind, aux_flag, ("peak_tail",), True, extra[kind]), rng)
    assert not np.isnan(A).any()
    rows = []

    def pooled(label, keep, strata=False):
        qs = {c: [] for c in PRIMARY}; us = {c: [] for c in PRIMARY}; warn = 0
        for m in range(m_draws):
            f = S.loc[keep].copy()
            f["qtc_per_10ms"] = Q.clean(A[m, keep.to_numpy()]) / 10
            fit, w = Q.cox(f, PRIMARY, strata=strata)
            warn += w
            for c in PRIMARY:
                qs[c].append(fit.params_[c]); us[c].append(fit.variance_matrix_.loc[c, c])
        sub = S.loc[keep]
        for c in PRIMARY:
            rows.append(dict(model_id=label, covariate=c, n=len(sub), events=int(sub[E].sum()),
                             qtc_observed=int(sub.src_A.eq("observed").sum()), qtc_imputed=int(sub.src_A.ne("observed").sum()),
                             imputations=m_draws, stratified=strata, fit_warnings=warn, **Q.rubin(qs[c], us[c])))

    everyone = pd.Series(True, index=S.index)
    pooled("mi_all", everyone)
    pooled("mi_all_stratified", everyone, strata=True)
    for c in ["france", "italy", "japan", "usa"]:
        pooled("mi_" + c, S.cohort.eq(c))
    pooled("mi_without_japan", S.cohort.ne("japan"))
    dest = out / "qtc_imputation"
    dest.mkdir(parents=True, exist_ok=True)
    res = pd.DataFrame(rows)
    res["input_sha256"] = sha(out / "combined_analysis.csv")
    res.to_csv(dest / "qtc_mi_models.csv", index=False)
    src = S.groupby(["cohort", "src_A"]).size().rename("n").reset_index()
    src.to_csv(dest / "qtc_mi_sources.csv", index=False)
    pt = res[res.covariate.eq("peak_tail")]
    print(pt[["model_id", "n", "events", "qtc_observed", "qtc_imputed", "hr", "lower", "upper", "p", "fmi"]].round(4).to_string(index=False))
    print(src.to_string(index=False))


# ------------------------------------------------------------------ common-assay bootstrap (variant clusters)
def _cox(frame, cov):
    return CoxPHFitter().fit(frame[[T, E] + cov], T, E, fit_options={"precision": COX_PRECISION})


def _score(m, frame):
    return concordance_index(frame[T], -m.predict_partial_hazard(frame), frame[E])


# ------------------------------------------------------------------ prior-event discrimination (USA + Italy, site-stratified)
PRIOR = {"base": BASE + ["prior_event_any"], "peak_tail": PRIMARY + ["prior_event_any"]}


def _prior_frame(d):
    pr = d[d.included_primary & d.cohort.isin(["usa", "italy"])].dropna(subset=["prior_event_any"]).reset_index(drop=True)
    verification.check("prior_history_counts", [len(pr), int(pr[E].sum())])
    return pr


def _cox_strata(frame, cov, strata="cohort"):
    return CoxPHFitter().fit(frame[[T, E, strata] + cov], T, E, strata=strata, fit_options={"precision": COX_PRECISION})


def _strat_c(frame, hazard, strata="cohort"):
    """Within-strata concordance, as lifelines' concordance_index_ computes it for a stratified fit."""
    correct = tied = pairs = 0
    for _, g in frame.assign(_h=np.asarray(hazard)).groupby(strata):
        if len(g) == 1:
            continue
        c, t, p = _concordance_summary_statistics(g[T].values, -g["_h"].values, g[E].values)
        correct, tied, pairs = correct + c, tied + t, pairs + p
    return _concordance_ratio(correct, tied, pairs)


def stage_bootstrap_prior(d, chunk, chunks, draws, out=OUT):
    """Gain in C-index from channel function beyond sex, QTc and a cardiac event before therapy, at the two sites that
    recorded prior events (model mayo_italy_prior_history: USA + Italy, site-specific baseline). Same variant-cluster
    resampling and seed as stage_bootstrap; apparent and bootstrap C-indices are within-site, as in model_metrics.csv."""
    prov = current_provenance(d, out)
    pr = _prior_frame(d)
    groups = [np.flatnonzero(pr.variant_id.eq(v).to_numpy()) for v in pr.variant_id.unique()]
    seeds = np.random.SeedSequence(BOOT_SEED).spawn(draws)
    mine = [b for b in range(draws) if b % chunks == chunk]
    rows, start = [], time.monotonic()
    for b in mine:
        rng = np.random.default_rng(seeds[b])
        pick = rng.integers(0, len(groups), len(groups))
        bs = pr.iloc[np.concatenate([groups[i] for i in pick])].reset_index(drop=True)
        row = dict(draw=b, input_sha256=prov)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                for k, cov in PRIOR.items():
                    m = _cox_strata(bs, cov)
                    if not np.isfinite(m.params_).all() or (m.standard_errors_ > UNSTABLE_DRAW_MAX_SE).any():
                        raise ValueError("unstable draw")
                    row[f"c_boot_{k}"] = _strat_c(bs, m.predict_partial_hazard(bs))
                    row[f"c_orig_{k}"] = _strat_c(pr, m.predict_partial_hazard(pr))
            row["ok"] = True
        except Exception as exc:
            row.update(ok=False, error=type(exc).__name__)
        rows.append(row)
    dest = out / "discrimination"
    dest.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(dest / f"bootstrap_prior_history_chunk{chunk}of{chunks}.csv", index=False)
    print(f"prior-history chunk {chunk}/{chunks}: {len(mine)} draws, {sum(r.get('ok', False) for r in rows)} ok, {time.monotonic() - start:.0f}s")


def stage_bootstrap(d, chunk, chunks, draws, out=OUT):
    """Bootstrap stage: one chunk of the variant-cluster bootstrap of the C-index in patients with both assays
    (ANALYSIS_RULES.md, Discrimination and the resampling unit, Assay comparison).
    """
    prov = current_provenance(d, out)
    cm = d[d.included_common].reset_index(drop=True)
    feats = {"base": BASE, "peak_tail": PRIMARY, "traff_score": BASE + ["traff_score"]}
    groups = [np.flatnonzero(cm.variant_id.eq(v).to_numpy()) for v in cm.variant_id.unique()]
    seeds = np.random.SeedSequence(BOOT_SEED).spawn(draws)
    mine = [b for b in range(draws) if b % chunks == chunk]
    rows, start = [], time.monotonic()
    for b in mine:
        rng = np.random.default_rng(seeds[b])
        pick = rng.integers(0, len(groups), len(groups))
        bs = cm.iloc[np.concatenate([groups[i] for i in pick])].reset_index(drop=True)
        row = dict(draw=b, input_sha256=prov)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                for k, cov in feats.items():
                    m = _cox(bs, cov)
                    if not np.isfinite(m.params_).all() or (m.standard_errors_ > UNSTABLE_DRAW_MAX_SE).any():
                        raise ValueError("unstable draw")
                    row[f"c_boot_{k}"], row[f"c_orig_{k}"] = _score(m, bs), _score(m, cm)
            row["ok"] = True
        except Exception as exc:
            row.update(ok=False, error=type(exc).__name__)
        rows.append(row)
    dest = out / "discrimination"
    dest.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(dest / f"bootstrap_common_chunk{chunk}of{chunks}.csv", index=False)
    print(f"chunk {chunk}/{chunks}: {len(mine)} draws, {sum(r.get('ok', False) for r in rows)} ok, {time.monotonic() - start:.0f}s")


def stage_assemble(d, out=OUT, source=SRC, version="2.11"):
    """Assemble stage: combine the bootstrap chunks into C-index gains with optimism correction and write the release
    summary.json.
    """
    dest = out / "discrimination"
    provenance = current_provenance(d, out)
    parts = sorted(dest.glob("bootstrap_common_chunk*.csv"))
    boot = pd.concat([pd.read_csv(p) for p in parts]).sort_values("draw").reset_index(drop=True)
    assert boot.draw.is_unique and len(boot) == BOOTSTRAP_DRAWS, len(boot)
    assert boot.input_sha256.eq(provenance).all(), "a common bootstrap chunk was drawn from a different combined_analysis.csv"
    ok = boot[boot.ok.astype(str).str.lower().eq("true")]
    assert len(ok) >= MIN_SUCCESSFUL_DRAWS_DISCRIMINATION
    cm = d[d.included_common].reset_index(drop=True)
    obs = {k: _score(_cox(cm, cov), cm) for k, cov in {"base": BASE, "peak_tail": PRIMARY, "traff_score": BASE + ["traff_score"]}.items()}
    common = dict(part="common", n=len(cm), events=int(cm[E].sum()), boot=BOOTSTRAP_DRAWS, boot_success=len(ok), boot_failed=BOOTSTRAP_DRAWS - len(ok),
                  seed=BOOT_SEED, resampling="variant clusters", input_sha256=provenance)
    rows = []
    for f in ("peak_tail", "traff_score"):
        gain_boot = ok[f"c_boot_{f}"] - ok["c_boot_base"]
        opt = (ok[f"c_boot_{f}"] - ok[f"c_orig_{f}"]) - (ok["c_boot_base"] - ok["c_orig_base"])
        rows.append(dict(**common, feature=f, c_base=obs["base"], c_feature=obs[f], delta_c=obs[f] - obs["base"],
                         ci_low=float(gain_boot.quantile(.025)), ci_high=float(gain_boot.quantile(.975)), optimism=float(opt.mean()),
                         delta_c_corrected=obs[f] - obs["base"] - float(opt.mean()),
                         c_base_corrected=obs["base"] - float((ok["c_boot_base"] - ok["c_orig_base"]).mean()),
                         c_feature_corrected=obs[f] - float((ok[f"c_boot_{f}"] - ok[f"c_orig_{f}"]).mean())))
    diff = ok.c_boot_peak_tail - ok.c_boot_traff_score
    rows.append(dict(**common, feature="peak_tail minus traff_score", delta_c=obs["peak_tail"] - obs["traff_score"],
                     ci_low=float(diff.quantile(.025)), ci_high=float(diff.quantile(.975)),
                     p_two_sided=float(min(1., 2 * min((diff <= 0).mean(), (diff >= 0).mean())))))
    pd.DataFrame(rows).to_csv(dest / "delta_c_common.csv", index=False)
    # The R primary bootstrap must come from this release's prescription cohort.
    r_primary = pd.read_csv(source / "discrimination.csv").set_index("model_id").loc["documented_prescription"]
    r_version = "2.10" if version == "2.11" else version
    draw_table = pd.read_csv(source / "bootstrap_documented_prescription.csv")
    draws = draw_table.dropna()
    assert len(draw_table) == int(r_primary.attempted) == BOOTSTRAP_DRAWS
    assert draw_table.draw.is_unique and len(draws) == int(r_primary.successful)
    pr = d[d.included_primary]
    m0, m1 = _cox(pr, BASE), _cox(pr, PRIMARY)
    assert np.isclose(m1.concordance_index_, r_primary.c_full_apparent, atol=NUMERIC_IDENTITY_TOLERANCE) and np.isclose(m0.concordance_index_, r_primary.c_base_apparent, atol=NUMERIC_IDENTITY_TOLERANCE)
    assert np.isclose(draws.gain.quantile(.025), r_primary.gain_lower) and np.isclose(draws.gain.quantile(.975), r_primary.gain_upper)
    pd.DataFrame([dict(part="primary", n=len(pr), events=int(pr[E].sum()), boot=int(r_primary.attempted), boot_success=int(r_primary.successful),
                       boot_failed=int(r_primary.failed), seed=BOOT_SEED, resampling=f"variant clusters (v{r_version} R survival run)",
                       input_sha256=sha(source / "bootstrap_documented_prescription.csv"), feature="peak_tail",
                       c_base=r_primary.c_base_apparent, c_feature=r_primary.c_full_apparent, delta_c=r_primary.gain_apparent,
                       ci_low=r_primary.gain_lower, ci_high=r_primary.gain_upper, optimism=r_primary.gain_apparent - r_primary.gain_corrected,
                       delta_c_corrected=r_primary.gain_corrected, c_base_corrected=r_primary.c_base_corrected,
                       c_feature_corrected=r_primary.c_full_corrected)]).to_csv(dest / "delta_c_primary.csv", index=False)
    # prior-event discrimination (USA + Italy): written only when its bootstrap chunks exist
    prior_parts = sorted(dest.glob("bootstrap_prior_history_chunk*.csv"))
    if version == "2.12" and not prior_parts:
        raise ValueError("Missing prior-history bootstrap. Run bootstrap_prior before assembly.")
    if prior_parts:
        pb = pd.concat([pd.read_csv(p) for p in prior_parts]).sort_values("draw").reset_index(drop=True)
        assert pb.draw.is_unique and len(pb) == BOOTSTRAP_DRAWS, len(pb)
        assert pb.input_sha256.eq(provenance).all(), "a prior-history bootstrap chunk was drawn from a different combined_analysis.csv"
        pok = pb[pb.ok.astype(str).str.lower().eq("true")]
        assert len(pok) >= MIN_SUCCESSFUL_DRAWS_DISCRIMINATION
        pr = _prior_frame(d)
        pobs = {k: _strat_c(pr, _cox_strata(pr, cov).predict_partial_hazard(pr)) for k, cov in PRIOR.items()}
        pmet = pd.read_csv(out / "model_metrics.csv").set_index("model_id").loc["mayo_italy_prior_history"]
        assert np.isclose(pobs["peak_tail"], pmet.concordance, atol=NUMERIC_IDENTITY_TOLERANCE) and np.isclose(pobs["base"], pmet.baseline_c, atol=NUMERIC_IDENTITY_TOLERANCE)
        pgain = pok.c_boot_peak_tail - pok.c_boot_base
        popt = (pok.c_boot_peak_tail - pok.c_orig_peak_tail) - (pok.c_boot_base - pok.c_orig_base)
        pd.DataFrame([dict(part="prior_history", n=len(pr), events=int(pr[E].sum()), boot=BOOTSTRAP_DRAWS, boot_success=len(pok), boot_failed=BOOTSTRAP_DRAWS - len(pok),
                           seed=BOOT_SEED, resampling="variant clusters", input_sha256=provenance, feature="peak_tail",
                           c_base=pobs["base"], c_feature=pobs["peak_tail"], delta_c=pobs["peak_tail"] - pobs["base"],
                           ci_low=float(pgain.quantile(.025)), ci_high=float(pgain.quantile(.975)), optimism=float(popt.mean()),
                           delta_c_corrected=pobs["peak_tail"] - pobs["base"] - float(popt.mean()),
                           c_base_corrected=pobs["base"] - float((pok.c_boot_base - pok.c_orig_base).mean()),
                           c_feature_corrected=pobs["peak_tail"] - float((pok.c_boot_peak_tail - pok.c_orig_peak_tail).mean()),
                           lr_chi2=float(pmet.lr_chi2), lr_p=float(pmet.lr_p))]).to_csv(dest / "delta_c_prior_history.csv", index=False)
    promote = module(ROOT / "src/kcnh2_breakthrough/models/documented_treatment_summary.py", "treated_promotion")
    summary = promote.build(source)
    if version == "2.12":
        summary.update(spec=version, decision_date="2026-11-19", decision="Bichat source identity corrections")
        summary["primary"]["bootstrap_source"] = (
            f"v2.12 corrected cohort; {BOOTSTRAP_DRAWS} variant-cluster draws, seed {BOOT_SEED}"
        )
        summary["input_sha256"] = {
            key if key.startswith("src/") else f"upstream/{Path(key).name}": digest
            for key, digest in summary["input_sha256"].items()
        }
        summary["input_sha256"]["upstream/bootstrap_documented_prescription.csv"] = sha(
            source / "bootstrap_documented_prescription.csv"
        )
        for path in (Path(__file__), ROOT / "src/kcnh2_breakthrough/models/documented_treatment.py"):
            summary["input_sha256"][str(path.relative_to(ROOT))] = sha(path)
    met = pd.read_csv(out / "model_metrics.csv").set_index("model_id")
    inter = pd.read_csv(out / "cohort_interaction.csv").set_index("population")
    mi = pd.read_csv(out / "qtc_imputation/qtc_mi_models.csv")
    if version == "2.12":
        assert mi.input_sha256.eq(provenance).all() and mi.imputations.eq(IMPUTATIONS).all(), "Missing or stale MI estimates"
    mi = mi[mi.covariate.eq("peak_tail")].set_index("model_id")
    km = json.load(open(out / "km_summary.json"))
    facts = json.load(open(out / "cohort_facts.json"))
    agents = pd.read_csv(out / "beta_blocker_agents.csv")
    summary.update(
        results_dir=f"results/documented_treatment_v{version}",
        site_estimates={c: {k: float(met.loc["cohort_" + c, k]) for k in ("hr", "lower", "upper", "p")} | {"n": int(met.loc["cohort_" + c, "n"]), "events": int(met.loc["cohort_" + c, "events"])} for c in ("france", "italy", "japan", "usa")},
        leave_one_site_out={c: {k: float(met.loc["loco_" + c, k]) for k in ("hr", "lower", "upper", "p")} for c in ("france", "italy", "japan", "usa")},
        site_interaction={p: dict(chi2=float(inter.loc[p, "chi2"]), df=int(inter.loc[p, "df"]), p=float(inter.loc[p, "p"])) for p in inter.index},
        qtc_imputation={k: dict(n=int(mi.loc[k, "n"]), events=int(mi.loc[k, "events"]), imputed=int(mi.loc[k, "qtc_imputed"]),
                                hr=float(mi.loc[k, "hr"]), lower=float(mi.loc[k, "lower"]), upper=float(mi.loc[k, "upper"]), p=float(mi.loc[k, "p"]))
                        for k in mi.index},
        common_discrimination={r["feature"]: {k: r[k] for k in ("delta_c", "ci_low", "ci_high") if k in r} for r in rows},
        km=km, cohort_facts=facts,
        beta_blocker_at_start={r.agent: int(r.n) for r in agents[(agents.population == "primary") & (agents.cohort == "all")].itertuples()},
        sensitivity={k: dict(n=int(met.loc[k, "n"]), events=int(met.loc[k, "events"]), hr=float(met.loc[k, "hr"]), lower=float(met.loc[k, "lower"]),
                             upper=float(met.loc[k, "upper"]), p=float(met.loc[k, "p"]))
                     for k in met.index if k not in ("primary_baseline", "common_baseline")},
        proportional_hazards={r.covariate: float(r.p) for r in pd.read_csv(out / "proportional_hazards.csv").query("model_id == 'primary' and transform == 'rank'").itertuples()},
        output_sha256={p.name: sha(p) for p in sorted(out.glob("*.csv"))},
        private_configuration_sha256=inputs.private_configuration(),
    )
    if (dest / "delta_c_prior_history.csv").exists():
        ph_ = pd.read_csv(dest / "delta_c_prior_history.csv").iloc[0]
        summary["prior_history_discrimination"] = {k: (int(ph_[k]) if k in ("n", "events") else float(ph_[k])) for k in
                                                   ("n", "events", "c_base", "c_feature", "delta_c", "ci_low", "ci_high", "optimism", "delta_c_corrected", "lr_chi2", "lr_p")}
    (out / "summary.json").write_text(json.dumps(summary, indent=2, default=str) + "\n")
    print(json.dumps({k: summary[k] for k in ("site_estimates", "site_interaction", "common_discrimination", "beta_blocker_at_start", "proportional_hazards")}, indent=1, default=str))
