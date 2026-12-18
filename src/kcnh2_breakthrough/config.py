"""Analysis constants of the release, read from config/analysis.yaml.

The YAML file gives each constant its value, unit and reason; this module exposes the values under upper-case names
so that code can refer to them. Values are used exactly as written there (integers stay integers).
"""
from __future__ import annotations

from .paths import REPO

CONSTANTS_FILE = REPO / "config/analysis.yaml"
SCHEMA = "kcnh2-analysis-constants/1"


def load(path=CONSTANTS_FILE) -> dict:
    """Return the constants file as a dictionary; stop if it is not a constants file of this schema."""
    import yaml

    doc = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(doc, dict) or doc.get("schema") != SCHEMA:
        raise ValueError(f"{path}: not a {SCHEMA} file")
    return doc


_DOC = load()
_VALUES = {name: entry["value"] for name, entry in _DOC["constants"].items()}
RELEASE = _DOC["release"]

PEAK_TAIL_RAW_PER_10PCT = _VALUES["peak_tail_raw_per_10pct"]
TRAFFICKING_RAW_PER_10PCT = _VALUES["trafficking_raw_per_10pct"]
PERCENT_WT_PER_RAW_UNIT = _VALUES["percent_wt_per_raw_unit"]
CLINICAL_EXAMPLE_RAW_CUT = _VALUES["clinical_example_raw_cut"]

QTC_MIN_MS = _VALUES["qtc_min_ms"]
QTC_MAX_MS = _VALUES["qtc_max_ms"]
QTC_IMPLAUSIBLE_ABOVE_MS = _VALUES["qtc_implausible_above_ms"]
QTC_UNIT_MS = _VALUES["qtc_unit_ms"]
IMPUTATION_QTC_CENTRE_MS = _VALUES["imputation_qtc_centre_ms"]
IMPUTATION_AGE_CENTRE_YEARS = _VALUES["imputation_age_centre_years"]

DAYS_PER_YEAR = _VALUES["days_per_year"]
MAX_PLAUSIBLE_FOLLOWUP_YEARS = _VALUES["max_plausible_followup_years"]
KM_LOGRANK_HORIZONS_YEARS = tuple(_VALUES["km_logrank_horizons_years"])
KM_RISK_TABLE_TIMES_YEARS = list(_VALUES["km_risk_table_times_years"])

PORE_FIRST_RESIDUE = _VALUES["pore_first_residue"]
PORE_LAST_RESIDUE = _VALUES["pore_last_residue"]

BOOTSTRAP_DRAWS = _VALUES["bootstrap_draws"]
IMPUTATIONS = _VALUES["imputations"]
MIN_SUCCESSFUL_DRAWS_DISCRIMINATION = _VALUES["min_successful_draws_discrimination"]
MIN_SUCCESSFUL_DRAWS_INTERACTION = _VALUES["min_successful_draws_interaction"]
UNSTABLE_DRAW_MAX_SE = _VALUES["unstable_draw_max_se"]

SEED_DISCRIMINATION_BOOTSTRAP = _VALUES["seed_discrimination_bootstrap"]
SEED_IMPUTATION = _VALUES["seed_imputation"]
SEED_INTERACTION_BOOTSTRAP = _VALUES["seed_interaction_bootstrap"]
SEED_HELDOUT_BOOTSTRAP = _VALUES["seed_heldout_bootstrap"]
SEED_FEATURE_MERGE_LEGACY = _VALUES["seed_feature_merge_legacy"]

COX_PRECISION = _VALUES["cox_precision"]
COX_PRECISION_PROMOTION_SUMMARY = _VALUES["cox_precision_promotion_summary"]
R_COXPH_ITER_MAX = _VALUES["r_coxph_iter_max"]
R_PARITY_HR_RTOL = _VALUES["r_parity_hr_rtol"]
R_PARITY_RTOL = _VALUES["r_parity_rtol"]
R_PARITY_ROBUST_CI_RTOL = _VALUES["r_parity_robust_ci_rtol"]
RELEASE_REPRODUCTION_RTOL = _VALUES["release_reproduction_rtol"]
NUMERIC_IDENTITY_TOLERANCE = _VALUES["numeric_identity_tolerance"]
PROMOTION_CHECK_TOLERANCE = _VALUES["promotion_check_tolerance"]
SEVERE_EVENT_TIME_TOLERANCE_YEARS = _VALUES["severe_event_time_tolerance_years"]
PORE_REFIT_HR_TOLERANCE = _VALUES["pore_refit_hr_tolerance"]
PORE_REFIT_HR_TOLERANCE_SYNTHETIC = _VALUES["pore_refit_hr_tolerance_synthetic"]

USA_RECENT_QTC_MAX_LAG_DAYS = _VALUES["usa_recent_qtc_max_lag_days"]
KM_DISPLAY_HORIZON_YEARS = _VALUES["km_display_horizon_years"]
KM_DISPLAY_TIMES_YEARS = tuple(_VALUES["km_display_times_years"])
KM_PUBLIC_GRID_PER_YEAR = _VALUES["km_public_grid_per_year"]
R_VERIFICATION_RTOL = _VALUES["r_verification_rtol"]
R_VERIFICATION_P_ATOL = _VALUES["r_verification_p_atol"]
R_VERIFICATION_LOGLIK_ATOL = _VALUES["r_verification_loglik_atol"]
R_SUPPORTING_FIT_EPS = _VALUES["r_supporting_fit_eps"]
KM_EXACT_TIME_NOTE_YEARS = tuple(_VALUES["km_exact_time_note_years"])
QTC_SUBGROUP_MAX_MS = _VALUES["qtc_subgroup_max_ms"]
QTC_SENSITIVITY_BELOW_MS = _VALUES["qtc_sensitivity_below_ms"]
QTC_SWEEP_MS = tuple(_VALUES["qtc_sweep_ms"])
QTC_INTERACTION_CENTRE_MS = _VALUES["qtc_interaction_centre_ms"]
R_VERIFICATION_COEF_SE_TOL = _VALUES["r_verification_coef_se_tol"]
