"""Source QTc fields of the non-USA sites and the QTc multiple-imputation model.

The imputation model is a set of linear submodels by site group (with and without an auxiliary QTc), drawn from
their posterior or by predictive mean matching; Cox estimates are pooled over the imputed data sets with Rubin's
rules (ANALYSIS_RULES.md, Missing data and QTc imputation).
"""
from __future__ import annotations
import importlib.util
import re
import warnings
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd

from kcnh2_breakthrough import inputs
from kcnh2_breakthrough.rules.documented_therapy import BETA_BLOCKER, NO_BETA_BLOCKER
from kcnh2_breakthrough.rules.qtc import ECG_SLOTS
from kcnh2_breakthrough.rules.record_corrections import JAPAN_SECOND_CENTRE, tables
from lifelines import CoxPHFitter, NelsonAalenFitter
from scipy import stats
from kcnh2_breakthrough.paths import REPO as ROOT
from kcnh2_breakthrough.config import (
    COX_PRECISION, IMPUTATION_AGE_CENTRE_YEARS, IMPUTATION_QTC_CENTRE_MS, NUMERIC_IDENTITY_TOLERANCE,
    QTC_IMPLAUSIBLE_ABOVE_MS, QTC_MAX_MS, QTC_MIN_MS
)
COMBINED = ROOT / "results/specialist_care_v2.9/combined_analysis.csv"
MAYO = inputs.path("mayo_workbook", verify=False)
JAPAN = inputs.path("japan_return_march", verify=False)
ITALY = inputs.path("milan_workbook", verify=False)
FRANCE = inputs.path("bichat_events", verify=False)
LO, HI, CENTRE = float(QTC_MIN_MS), float(QTC_MAX_MS), IMPUTATION_QTC_CENTRE_MS
T, E = "duration", "event"
KIND_ROWS = {"nonmayo": lambda P: P.cohort.ne("usa"),
             "mayo_entry": lambda P: P.cohort.eq("usa"),
             "mayo_onbb": lambda P: P.cohort.eq("usa")}
SUBMODELS = {"S1": ("nonmayo", True), "S2": ("nonmayo", False),
             "S3": ("mayo_entry", True), "S4": ("mayo_entry", False),
             "S5": ("mayo_onbb", True), "S6": ("mayo_onbb", False)}


def close(a, b, tol=NUMERIC_IDENTITY_TOLERANCE) -> bool:
    """True when two arrays agree within `tol`, treating matching missing values as equal."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return bool(np.all((np.abs(a - b) <= tol) | (np.isnan(a) & np.isnan(b))))


def clean(q):
    """Spec section 6 cleaning of a measured or imputed QTc (ms)."""
    return np.clip(np.asarray(q, float), LO, HI)


def japan_fields() -> pd.DataFrame:
    """QTc and age fields of the Japanese sites from the first Japanese return, one row per carrier (ANALYSIS_RULES.md,
    QTc).
    """
    raw = pd.read_excel(JAPAN, sheet_name="KCNH2_Collaboration_Data")
    sid, ctr = raw.Study_ID.astype(str).str.strip(), raw.Center_Study_Name.astype(str).str.strip()
    keep = np.array([(c, s) not in tables().JAPAN_DROP_DUPLICATES for c, s in zip(ctr, sid)])
    raw, sid, ctr = raw[keep].copy(), sid[keep], ctr[keep]
    pid = sid.copy()                                       # spec section 2 rule for reused Study_IDs
    reused = sid.groupby(sid).transform(lambda s: ctr[s.index].nunique() > 1)
    for i in sorted(set(sid[reused])):
        rows = raw.index[sid.eq(i)]
        first = next((r for r in rows if ctr[r] != JAPAN_SECOND_CENTRE), rows[0])
        for r in rows:
            if r != first:
                pid[r] = f"{i}-{ctr[r].lower().replace(' ', '')}"
    pre = pd.to_numeric(raw.QTc_Baseline_Pre_BB, errors="coerce")
    on = pd.to_numeric(raw.QTc_on_Beta_Blocker, errors="coerce")
    for (c, i), (_, text, value, _) in tables().JAPAN_QTC_TEXT.items():   # registry repair of a QTc typed as text
        m = ctr.eq(c) & sid.eq(i)
        assert m.sum() == 1 and str(raw.loc[m, "QTc_Baseline_Pre_BB"].iloc[0]).strip() == text
        on[m] = value
    fam = [[f"{c}:F{f}" for f in (a, b) if pd.notna(f)] for c, a, b in zip(ctr, raw.Family, raw.Family_ID)]
    out = pd.DataFrame({"patient_id": pid, "raw_centre": ctr, "pre_raw": pre, "on_raw": on,
                        "pre_cell_text": raw.QTc_Baseline_Pre_BB.where(raw.QTc_Baseline_Pre_BB.notna() & pre.isna()),
                        "family_keys": fam, "bb_drug": raw.Beta_Blocker_Name})
    assert out.patient_id.is_unique
    return out


def italy_fields() -> pd.DataFrame:
    """QTc and age fields of the Italian site, one row per carrier (ANALYSIS_RULES.md, QTc)."""
    it = pd.read_excel(ITALY, sheet_name="Foglio1")
    out = pd.DataFrame({"patient_id": it.ID.astype(str).str.strip().str.lower(),
                        "pre_raw": pd.to_numeric(it["Basal QTc"], errors="coerce"),
                        "on_raw": pd.to_numeric(it["QTc on BB"], errors="coerce"), "bb_drug": it["Type of BB"]})
    assert out.patient_id.is_unique
    return out


def france_fields() -> pd.DataFrame:
    """QTc and age fields of the French site, one row per carrier (ANALYSIS_RULES.md, QTc)."""
    fr = pd.read_excel(FRANCE, dtype=object)
    on_col = "qtc_after médication"
    out = pd.DataFrame({"patient_id": fr.patient_id.astype(str).str.strip(),
                        "pre_raw": pd.to_numeric(fr.qtc_baseline, errors="coerce"),
                        "on_raw": pd.to_numeric(fr[on_col], errors="coerce"), "bb_drug": fr.bblocker_name})
    assert out.patient_id.is_unique
    return out


def mayo_fields(usa: pd.DataFrame) -> pd.DataFrame:
    """Dated ECG / beta-blocker timeline per eligible Mayo carrier (same parsing as rules/first_visit_follow_up.py)."""
    raw = pd.read_excel(MAYO, sheet_name="Indel and Missense KCNH2")
    raw.columns = [str(c).strip() for c in raw.columns]
    usa = usa.set_index("patient_id")
    rows = []
    for _, r in raw.iterrows():
        pid = str(r.MAYOID).strip()
        if pid not in usa.index:
            continue
        u = usa.loc[pid]

        def date(col):
            value = r.get(col)
            fix = tables().USA_DATE_CORRECTIONS.get((pid, re.sub(r"[^a-z0-9]+", "_", col.lower()).strip("_")))
            if fix:
                assert str(value).strip() == fix[0] or str(value).split()[0] == fix[0].split()[0], (pid, col)
                value = fix[1]
            return pd.to_datetime(value, errors="coerce")

        entry, last = date("First Date MJA Visit"), date("Last Date Mayo Followup")
        assert entry == pd.Timestamp(u.first_mayo_date) and last == pd.Timestamp(u.last_mayo_followup), pid
        event = pd.Timestamp(u.event_date) if u[E] == 1 else pd.NaT
        regimens = [(date(f"{s} Treatment Start Date"), r.get(f"{s} Treatment (name)").strip())
                    for s in ("First", "2nd", "3rd", "4th", "5th")
                    if isinstance(r.get(f"{s} Treatment (name)"), str) and r.get(f"{s} Treatment (name)").strip()]
        k = next((i for i, (_, n) in enumerate(regimens) if BETA_BLOCKER.search(n)), None)
        bb = regimens[k][0] if k is not None else pd.NaT
        stop = (next((d for d, n in regimens[k + 1:] if pd.notna(d) and d > bb and not BETA_BLOCKER.search(n)
                      and NO_BETA_BLOCKER.search(n)), pd.NaT) if k is not None else pd.NaT)
        assert (pd.isna(bb) and pd.isna(u.v2_bb_start_date)) or bb == pd.Timestamp(u.v2_bb_start_date), pid
        ecgs = []
        for s in ECG_SLOTS:
            d, q = date(f"{s} QTc Date"), pd.to_numeric(r.get(f"{s} QTc"), errors="coerce")
            if pd.notna(d) and pd.notna(q) and q <= QTC_IMPLAUSIBLE_ABOVE_MS:
                ecgs.append((d, float(q), s, str(r.get(f"{s} QTc prolonging meds?")).strip().lower()))
        ecgs.sort()

        def usable(d):   # never use an ECG after the event or after last follow-up
            return d <= entry or (d < event if pd.notna(event) else d <= last)

        def state(d):
            if pd.isna(bb):
                return "never_bb"
            if d <= bb:   # a same-day ECG is the pre-treatment ECG (spec Q1)
                return "pre_bb"
            return "after_bb_stop" if pd.notna(stop) and d > stop else "on_bb"

        pre_entry = [e for e in ecgs if e[0] <= entry]
        post = [e for e in ecgs if e[0] > entry and usable(e[0])]
        cur, post1 = (pre_entry[-1] if pre_entry else None), (post[0] if post else None)
        onbb_le = [e for e in pre_entry if state(e[0]) == "on_bb"]
        onbb_gt = [e for e in post if state(e[0]) == "on_bb"]
        sel = onbb_le[-1] if onbb_le else (onbb_gt[0] if onbb_gt else None)
        onbb_any_after = [e for e in ecgs if e[0] > entry and state(e[0]) == "on_bb"]
        prebb = [e for e in ecgs if pd.notna(bb) and e[0] <= bb and usable(e[0])]
        prebb = prebb[-1] if prebb else None
        end = event if pd.notna(event) else last
        target_state = state(cur[0]) if cur else state(entry)
        assert close([cur[1] if cur else np.nan], [u.qtc_baseline]), pid   # reproduces v2.3 entry QTc
        rows.append(dict(
            patient_id=pid, mayo_n_ecg=len(ecgs),
            mayo_n_ecg_not_usable=sum(e[0] > entry and not usable(e[0]) for e in ecgs),
            mayo_cur_state=target_state if cur else "missing", mayo_cur_qt_drug=cur[3] if cur else "",
            mayo_cur_days_before_entry=(entry - cur[0]).days if cur else np.nan,
            mayo_post1_raw=post1[1] if post1 else np.nan,
            mayo_post1_days_after_entry=(post1[0] - entry).days if post1 else np.nan,
            mayo_first_later_ecg_after_event=bool(pd.notna(event) and not post and any(e[0] > entry for e in ecgs)),
            bb_between=bool(post1 and state(post1[0]) == "on_bb" and target_state != "on_bb"),
            mayo_onbb_raw=sel[1] if sel else np.nan,
            mayo_onbb_days_after_entry=(sel[0] - entry).days if sel else np.nan,
            mayo_onbb_days_after_bb=(sel[0] - bb).days if sel else np.nan,
            mayo_onbb_qt_drug=sel[3] if sel else "",
            mayo_onbb_only_after_event=bool(sel is None and pd.notna(event) and onbb_any_after),
            mayo_prebb_raw=prebb[1] if prebb else np.nan,
            mayo_prebb_days_before_bb=(bb - prebb[0]).days if prebb else np.nan,
            ever_bb_dated=pd.notna(bb), bb_started_after_entry=bool(pd.notna(bb) and bb > entry),
            bb_in_window=bool(pd.notna(bb) and bb < end and (pd.isna(stop) or stop > entry)),
            mayo_bb_drug=regimens[k][1] if k is not None else None))
    out = pd.DataFrame(rows).assign(cohort="usa")
    assert len(out) == len(usa)
    return out


def union_groups(P: pd.DataFrame) -> np.ndarray:
    """Cross-validation groups: carriers sharing a variant or a recorded Japan family are one group."""
    parent = list(range(len(P)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    members = defaultdict(list)
    for i, (v, fams) in enumerate(zip(P.variant_key, P.family_keys)):
        members["v:" + v].append(i)
        for f in fams:
            members["f:" + f].append(i)
    for idx in members.values():
        for j in idx[1:]:
            parent[find(j)] = find(idx[0])
    return np.array([find(i) for i in range(len(P))])


def load() -> tuple[pd.DataFrame, dict]:
    """Read the release 2.9 analysis set and the source QTc fields used by the imputation model."""
    df = pd.read_csv(COMBINED, low_memory=False)
    df["patient_id"] = df.patient_id.astype(str)
    P = df[df.eligible.astype(bool)].copy().reset_index(drop=True)
    assert np.allclose(P.traff_score_raw.dropna() / .4, P.traff_score.dropna())
    assert np.allclose(P.LQT2_penetrance_adj_raw.dropna() / .1, P.LQT2_penetrance_adj.dropna())
    P["an"] = P.sex_numeric.notna() & P.peak_tail.notna()
    P["cc"] = P.included_primary.astype(bool)
    assert not (P.cc & ~P.an).any()
    P["site"] = P.cohort
    P["centre"] = np.where(P.cohort.eq("japan"), P.center_study_name.astype(str), P.cohort)
    P["qtc_current"] = P.qtc_per_10ms * 10
    audit = {}
    # ---- non-Mayo raw joins (exact one-to-one; values must equal the v2.3 file)
    P["pre_raw"], P["on_raw"] = np.nan, np.nan
    P["bb_drug"] = P["pre_cell_text"] = None
    families = {}
    for cohort, fields in [("japan", japan_fields()), ("italy", italy_fields()), ("france", france_fields())]:
        rows = P.index[P.cohort.eq(cohort)]
        j = P.loc[rows, ["patient_id"]].merge(fields, on="patient_id", how="left", validate="one_to_one",
                                              indicator=True)
        assert j._merge.eq("both").all(), f"{cohort}: unmatched eligible carriers"
        assert close(j.on_raw, P.loc[rows, "qtc_onbb"]), f"{cohort}: on-BB QTc differs from v2.3 file"
        assert close(j.pre_raw, P.loc[rows, "qtc_baseline"]), f"{cohort}: pre-BB QTc differs from v2.3 file"
        assert close(clean(j.on_raw), P.loc[rows, "qtc_current"]), f"{cohort}: current QTc is not on-BB QTc"
        for c in ["pre_raw", "on_raw", "bb_drug"] + (["pre_cell_text"] if cohort == "japan" else []):
            P.loc[rows, c] = j[c].values
        if cohort == "japan":
            assert (j.raw_centre.values == P.loc[rows, "centre"].values).all()
            families = dict(zip(j.patient_id, j.family_keys))
        audit[f"join_{cohort}"] = f"{len(rows)} eligible carriers matched one-to-one; on-BB and pre-BB values identical"
    P["family_keys"] = [families.get(p, []) if c == "japan" else [] for c, p in zip(P.cohort, P.patient_id)]
    # ---- Mayo dated timeline
    usa = P[P.cohort.eq("usa")]
    mf = mayo_fields(usa)
    P = P.merge(mf, on=["cohort", "patient_id"], how="left", validate="one_to_one")
    flags_bool = [c for c in mf if mf[c].dtype == bool]
    P[flags_bool] = P[flags_bool].astype("boolean").fillna(False).astype(bool)
    P["bb_drug"] = P.bb_drug.where(P.cohort.ne("usa"), P.mayo_bb_drug)
    audit["join_usa"] = (f"{len(usa)} eligible carriers re-derived from the raw workbook; entry QTc and "
                         "beta-blocker start identical to v2.3")
    # ---- per-target observed values, auxiliaries, ages (all cleaned QTc in ms)
    usa_m, non = P.cohort.eq("usa"), P.cohort.ne("usa")
    P["y_nonmayo"] = np.where(non, clean(P.on_raw), np.nan)
    P["aux_nonmayo"] = np.where(non, clean(P.pre_raw), np.nan)
    P["y_mayo_entry"] = np.where(usa_m, P.qtc_current, np.nan)
    P["aux_mayo_entry"] = np.where(usa_m, clean(P.mayo_post1_raw), np.nan)
    P["y_mayo_onbb"] = np.where(usa_m, clean(P.mayo_onbb_raw), np.nan)
    P["aux_mayo_onbb"] = np.where(usa_m, clean(P.mayo_prebb_raw), np.nan)
    P["age_nonmayo"] = P.bblocker_age_started
    P["age_mayo_entry"] = P["age_mayo_onbb"] = P.entry_age
    P["obs_A"] = P.qtc_current
    inwin = usa_m & P.bb_in_window.astype(bool)
    P["obs_B"] = np.where(inwin, P.y_mayo_onbb, P.obs_A)
    P["kind_B_mayo_onbb"] = inwin
    assert close(np.where(non, P.y_nonmayo, P.y_mayo_entry), P.obs_A)
    # ---- auxiliary covariates for CV only
    pb = P.proband.astype(str).str.lower().str.strip()
    P["proband01"] = pb.map({"yes": 1, "p": 1, "proband": 1, "no": 0, "f": 0, "family": 0,
                             "related to an affected family member": 0})
    P["nonselective_bb"] = P.bb_drug.astype(str).str.lower().str.contains("nadolol|propranolol").astype(float)
    P.loc[P.bb_drug.isna() | P.bb_drug.astype(str).str.strip().eq(""), "nonselective_bb"] = np.nan
    P["variant_key"] = P.variant_id.astype(str).str.upper().str.strip().where(P.variant_id.notna(),
                                                                              "NA_" + P.patient_id)
    P["cv_group"] = union_groups(P)
    # Nelson-Aalen cumulative hazard on the analysable set (imputation auxiliary; White & Royston 2009)
    an = P[P.an]
    na = NelsonAalenFitter().fit(an[T], an[E])
    P["H"] = na.cumulative_hazard_at_times(P[T]).to_numpy()
    # source assignment for each target
    P["src_A"] = np.select(
        [P.obs_A.notna(), non & P.aux_nonmayo.notna(), non, usa_m & P.aux_mayo_entry.notna()],
        ["observed", "S1", "S2", "S3"], "S4")
    P["src_B"] = np.select(
        [P.obs_B.notna(), inwin & P.aux_mayo_onbb.notna(), inwin], ["observed", "S5", "S6"], P.src_A)
    return P, audit


def design(P: pd.DataFrame, kind: str, aux: bool, assay=(), outcome=False, extra=()) -> pd.DataFrame:
    """Design matrix of one imputation submodel: site terms, auxiliary QTc, sex, age per 10 years, optional assay and
    outcome terms (ANALYSIS_RULES.md, Missing data and QTc imputation).
    """
    X = pd.DataFrame({"intercept": 1.0}, index=P.index)
    if kind == "nonmayo":
        for s in ("france", "japan"):
            X[f"site_{s}"] = P.site.eq(s).astype(float)
    if aux:
        a = P[f"aux_{kind}"] - CENTRE
        X["aux_qtc"] = a
        if kind == "nonmayo":
            for s in ("france", "japan"):
                X[f"aux_qtc_x_{s}"] = a * P.site.eq(s)
        if kind == "mayo_entry":
            X["bb_started_between"] = P.bb_between.astype(float)
    X["male"] = P.sex_numeric.astype(float)
    X["age_per_10y"] = (P[f"age_{kind}"] - IMPUTATION_AGE_CENTRE_YEARS) / 10
    for c in extra:
        X[c] = P[c]
    for c in assay:
        X[c] = P[c]
    if outcome:
        X["event"] = P[E].astype(float)
        X["nelson_aalen_H"] = P.H
    return X


class Linear:
    """Normal linear imputation model with proper posterior draws (van Buuren 2018, Algorithm 3.1)."""

    def __init__(self, X: pd.DataFrame, y):
        # a column constant in the training rows (e.g. no events in a sparse Mayo fold) is not estimable
        self.dropped = [c for c in X.columns if c != "intercept" and X[c].nunique() < 2]
        self.cols = [c for c in X.columns if c not in self.dropped]
        self.X, self.y = X[self.cols].to_numpy(float), np.asarray(y, float)
        assert np.isfinite(self.X).all() and np.isfinite(self.y).all()
        self.xtx_inv = np.linalg.inv(self.X.T @ self.X)
        self.beta = self.xtx_inv @ self.X.T @ self.y
        resid = self.y - self.X @ self.beta
        self.df = len(self.y) - self.X.shape[1]
        assert self.df > 5
        self.s2 = float(resid @ resid / self.df)
        self.chol = np.linalg.cholesky(self.xtx_inv)

    def mean(self, X):
        """Predicted mean for the rows of X."""
        return X[self.cols].to_numpy(float) @ self.beta

    def interval(self, X, level=.90):
        """Prediction interval for the rows of X at the given level."""
        Xm = X[self.cols].to_numpy(float)
        h = np.einsum("ij,jk,ik->i", Xm, self.xtx_inv, Xm)
        half = stats.t.ppf(.5 + level / 2, self.df) * np.sqrt(self.s2 * (1 + h))
        return Xm @ self.beta - half, Xm @ self.beta + half

    def impute(self, X, rng, pmm=False, donors=5):
        """Draw imputed values for the rows of X from the posterior of the linear model, or by predictive mean
        matching.
        """
        s2 = self.s2 * self.df / rng.chisquare(self.df)
        beta = self.beta + np.sqrt(s2) * self.chol @ rng.standard_normal(len(self.beta))
        Xm = X[self.cols].to_numpy(float)
        if not pmm:
            return Xm @ beta + np.sqrt(s2) * rng.standard_normal(len(Xm))
        fitted = self.X @ self.beta                     # type-1 predictive mean matching
        return np.array([self.y[rng.choice(np.argsort(np.abs(fitted - t))[:donors])] for t in Xm @ beta])


def submodel_rows(P, name):
    """Rows of P that the named imputation submodel is fitted on."""
    kind, aux = SUBMODELS[name]
    m = KIND_ROWS[kind](P) & P[f"y_{kind}"].notna() & P.sex_numeric.notna() & P[f"age_{kind}"].notna()
    return m & P[f"aux_{kind}"].notna() if aux else m


def cox(frame: pd.DataFrame, covs, strata=False, robust=False):
    """Fit a Cox model (Efron ties) on complete rows, optionally stratified by site or with variant-clustered robust
    errors.
    """
    cols = [T, E] + list(covs) + (["cohort"] if strata else []) + (["variant_id"] if robust else [])
    d = frame[cols]
    assert not d.isna().any().any() and (d[T] > 0).all()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        m = CoxPHFitter().fit(d, T, E, strata="cohort" if strata else None,
                              cluster_col="variant_id" if robust else None, robust=robust,
                              fit_options={"precision": COX_PRECISION})
    return m, len(w)


def rubin(q, u) -> dict:
    """Rubin (1987) pooling of a log-hazard ratio across imputations."""
    q, u = np.asarray(q, float), np.asarray(u, float)
    m = len(q)
    qbar, ubar, b = q.mean(), u.mean(), q.var(ddof=1)
    tot = ubar + (1 + 1 / m) * b
    r = (1 + 1 / m) * b / ubar
    df = (m - 1) * (1 + 1 / r) ** 2 if r > 1e-12 else np.inf
    se = np.sqrt(tot)
    crit = stats.t.ppf(.975, df) if np.isfinite(df) else stats.norm.ppf(.975)
    p = 2 * (stats.t.sf(abs(qbar) / se, df) if np.isfinite(df) else stats.norm.sf(abs(qbar) / se))
    fmi = (r + 2 / (df + 3)) / (1 + r) if np.isfinite(df) else 0.0
    return dict(coef=qbar, se=se, hr=np.exp(qbar), lower=np.exp(qbar - crit * se), upper=np.exp(qbar + crit * se),
                p=p, df=df, fmi=fmi, mc_se_coef=np.sqrt(b / m))

