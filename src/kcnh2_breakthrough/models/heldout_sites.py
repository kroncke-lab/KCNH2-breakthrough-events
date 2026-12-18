"""Step 09g: discrimination at held-out sites (release 2.12; no display item).

Leave-one-site-out: fit sex + QTc (base) and sex + QTc + current on the other three sites (Cox, Efron),
predict the linear predictor in the held-out site, and compute Harrell's C there. Pooled C uses only
pairs within the same held-out site (linear predictors from different training fits are not compared).
Uncertainty for the pooled gain: 1,000 variant-cluster resamples of the held-out patients, fitted models
held fixed (seed 20261103). Complements the existing held-out calibration/Brier check
(exploratory addendum 2, `exploratory_absolute_risk/summary.json` site_validation).
Usage: python pipeline/09_heldout_sites.py [--version 2.12 --results DIR]
Output: exploratory_heldout_sites/ in the selected release (default 2.11).
"""
import argparse
from pathlib import Path
import json, hashlib, warnings
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from kcnh2_breakthrough.paths import REPO as ROOT
from kcnh2_breakthrough.config import BOOTSTRAP_DRAWS, NUMERIC_IDENTITY_TOLERANCE, SEED_HELDOUT_BOOTSTRAP


def main():
    """Fit on three sites, predict at the fourth and compute the C-index at each held-out site, with a pooled gain and
    its bootstrap interval (Table S3; ANALYSIS_RULES.md, Held-out sites).
    """
    warnings.filterwarnings("ignore")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", choices=["2.11", "2.12"], default="2.11")
    parser.add_argument("--results", type=Path, help="directory containing this release's combined analysis and model metrics")
    args = parser.parse_args()
    RES = args.results or ROOT / "results" / f"documented_treatment_v{args.version}"
    SRC = RES / "combined_analysis.csv"
    OUT = RES / "exploratory_heldout_sites"
    d = pd.read_csv(SRC, low_memory=False)
    p = d[d.included_primary.eq(True)].reset_index(drop=True)
    expected = pd.read_csv(RES / "model_metrics.csv").set_index("model_id").loc["primary"]
    assert (len(p), int(p.event.sum())) == (expected.n, expected.events)
    M = {"base": ["sex_numeric", "qtc_per_10ms"], "current": ["sex_numeric", "qtc_per_10ms", "peak_tail"]}

    def pairs(t, e, lp):
        """Harrell concordant/comparable counts (lifelines convention for tied times)."""
        t, e, lp = map(np.asarray, (t, e, lp)); conc = comp = 0.0
        for i in np.where(e == 1)[0]:
            j = (t > t[i]) | ((t == t[i]) & (e == 0))
            comp += j.sum(); conc += (lp[i] > lp[j]).sum() + 0.5 * (lp[i] == lp[j]).sum()
        return conc, comp

    lp = {k: np.zeros(len(p)) for k in M}; rows = []
    for s in sorted(p.cohort.unique()):
        tr, te = p.cohort.ne(s), p.cohort.eq(s)
        for k, cols in M.items():
            c = CoxPHFitter().fit(p.loc[tr, ["duration", "event"] + cols], "duration", "event")
            lp[k][te.values] = c.predict_log_partial_hazard(p.loc[te, cols]).values
        r = dict(site=s, n=int(te.sum()), events=int(p.loc[te, "event"].sum()))
        for k in M:
            cc, cm = pairs(p.loc[te, "duration"], p.loc[te, "event"], lp[k][te.values]); r[f"c_{k}"] = cc / cm
            assert abs(r[f"c_{k}"] - concordance_index(p.loc[te, "duration"], -lp[k][te.values], p.loc[te, "event"])) < NUMERIC_IDENTITY_TOLERANCE
        r["gain"] = r["c_current"] - r["c_base"]; rows.append(r)

    def pooled(idx):
        out = {}
        for k in M:
            cc = cm = 0.0
            for s in p.cohort.unique():
                q = idx[p.cohort.values[idx] == s]
                a, b = pairs(p.duration.values[q], p.event.values[q], lp[k][q]); cc += a; cm += b
            out[k] = cc / cm
        return out

    allidx = np.arange(len(p)); pc = pooled(allidx)
    rng = np.random.default_rng(SEED_HELDOUT_BOOTSTRAP); g = []
    var_rows = {s: {v: np.where((p.cohort == s) & (p.variant_id == v))[0] for v in p.loc[p.cohort == s, "variant_id"].unique()}
                for s in p.cohort.unique()}
    for _ in range(BOOTSTRAP_DRAWS):
        idx = np.concatenate([np.concatenate([vr[v] for v in rng.choice(list(vr), len(vr))]) for vr in var_rows.values()])
        b = pooled(idx); g.append(b["current"] - b["base"])
    rows.append(dict(site="pooled within-site", n=len(p), events=int(p.event.sum()), c_base=pc["base"],
                     c_current=pc["current"], gain=pc["current"] - pc["base"],
                     gain_lo=float(np.percentile(g, 2.5)), gain_hi=float(np.percentile(g, 97.5))))
    res = pd.DataFrame(rows); OUT.mkdir(exist_ok=True)
    res.round(6).to_csv(OUT / "heldout_site_concordance.csv", index=False)
    metadata = dict(date="2026-11-03", status="exploratory; not in manuscript", seed=SEED_HELDOUT_BOOTSTRAP, draws=BOOTSTRAP_DRAWS,
                    input_sha256=hashlib.sha256(SRC.read_bytes()).hexdigest())
    if args.version == "2.12":
        metadata.update(date="2026-11-19", status="Table S3", version=args.version)
    (OUT / "summary.json").write_text(json.dumps(metadata, indent=1))
    print(res.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
