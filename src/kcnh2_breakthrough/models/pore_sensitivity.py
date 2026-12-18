"""Step 09f: the primary model with a pore-region term (release 2.12; no display item).

Pore region = KCNH2 residues 550-650 (Moss et al., Circulation 2002;105:794-9). Residue number parsed
from `variant_id` (one-letter missense label, e.g. A561V). Efron ties.
Usage: python pipeline/09_pore_sensitivity.py [--version 2.12 --results DIR]
Writes pore_adjustment.csv in the selected release (default 2.11).
"""
import argparse
from pathlib import Path
import re, hashlib
import pandas as pd
from lifelines import CoxPHFitter
from scipy.stats import chi2

from kcnh2_breakthrough.paths import REPO as ROOT
from kcnh2_breakthrough.config import (
    PORE_FIRST_RESIDUE, PORE_LAST_RESIDUE, PORE_REFIT_HR_TOLERANCE, PORE_REFIT_HR_TOLERANCE_SYNTHETIC
)
from kcnh2_breakthrough.private_registry import synthetic_mode


def main():
    """Refit the primary model with a pore-region term and test current loss beyond it (Figure S4; ANALYSIS_RULES.md,
    Sensitivity analyses).
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", choices=["2.11", "2.12"], default="2.11")
    parser.add_argument("--results", type=Path, help="directory containing this release's combined analysis and model metrics")
    args = parser.parse_args()
    RES = args.results or ROOT / "results" / f"documented_treatment_v{args.version}"
    SRC = RES / "combined_analysis.csv"
    d = pd.read_csv(SRC, low_memory=False)
    p = d[d.included_primary.eq(True)].copy()
    expected = pd.read_csv(RES / "model_metrics.csv").set_index("model_id").loc["primary"]
    assert (len(p), int(p.event.sum())) == (expected.n, expected.events)
    p["residue"] = p.variant_id.map(lambda s: int(re.match(r"^[A-Z](\d+)[A-Z]$", str(s)).group(1)))
    p["pore"] = p.residue.between(PORE_FIRST_RESIDUE, PORE_LAST_RESIDUE).astype(int)
    T, E, B = "duration", "event", ["sex_numeric", "qtc_per_10ms"]
    fit = lambda cols: CoxPHFitter().fit(p[[T, E] + cols], T, E)
    full, nocur, prim = fit(B + ["pore", "peak_tail"]), fit(B + ["pore"]), fit(B + ["peak_tail"])
    s, q = full.summary.loc["peak_tail"], full.summary.loc["pore"]
    lr = 2 * (full.log_likelihood_ - nocur.log_likelihood_)
    # The refit uses lifelines' default convergence and the stored primary fit a tighter one. On the study data the
    # two agree to 1e-8; synthetic data converge less tightly, so the check is looser there.
    tol = PORE_REFIT_HR_TOLERANCE_SYNTHETIC if synthetic_mode() else PORE_REFIT_HR_TOLERANCE
    assert abs(prim.summary.loc["peak_tail", "exp(coef)"] - expected.hr) < tol
    row = dict(model="sex + QTc + pore + current", n=len(p), events=int(p[E].sum()),
               pore_patients=int(p.pore.sum()), pore_events=int(p.loc[p.pore.eq(1), E].sum()),
               pore_variants=int(p.loc[p.pore.eq(1), "variant_id"].nunique()),
               hr_current=s["exp(coef)"], lo_current=s["exp(coef) lower 95%"], hi_current=s["exp(coef) upper 95%"],
               hr_pore=q["exp(coef)"], lo_pore=q["exp(coef) lower 95%"], hi_pore=q["exp(coef) upper 95%"],
               lr_current_beyond_pore=lr, p_lr=chi2.sf(lr, 1),
               hr_current_primary=prim.summary.loc["peak_tail", "exp(coef)"],
               input_sha256=hashlib.sha256(SRC.read_bytes()).hexdigest())
    pd.DataFrame([row]).to_csv(RES / "pore_adjustment.csv", index=False)
    print(pd.Series(row).to_string())


if __name__ == "__main__":
    main()
