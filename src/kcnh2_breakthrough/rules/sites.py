"""Sites and analysed populations.

Rule in force: four sites contributed (France, Italy, Japan, USA). Three nested populations are used: the site
registry (every unique KCNH2 carrier in the site data whose variant is in scope), the patients followed during
treatment (registry carriers with positive follow-up during documented beta-blocker therapy) and the primary analysis
cohort (those with sex, QTc and peak tail current available). Duplicate source records and records without a KCNH2
variant are removed before any count.

Spec: ANALYSIS_RULES.md, Sites and analysed populations.
"""
from __future__ import annotations

import pandas as pd

SITES = ("france", "italy", "japan", "usa")
#: Terms of the primary model: male sex, QTc per 10 ms, peak tail current loss per 10 percentage points.
BASE_TERMS = ["sex_numeric", "qtc_per_10ms"]
PRIMARY_TERMS = BASE_TERMS + ["peak_tail"]
#: Variant-level terms carried for the assay comparison and for reference.
FEATURE_TERMS = ["peak_tail", "traff_score", "LQT2_penetrance_adj"]


def complete(frame: pd.DataFrame, terms) -> pd.Series:
    """Rows with every term present."""
    return frame[terms].notna().all(axis=1)
