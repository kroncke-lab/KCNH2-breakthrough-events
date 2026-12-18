"""Peak tail current loss and trafficking loss: model scales.

Rule in force: peak tail current is expressed as a percentage of wild-type current, limited to 0-100 % (a variant
with current above wild type has no loss). Loss runs from 0 % (wild-type current) to 100 % (no current) and enters
the models per 10 percentage points. The variant table stores loss as a score from 0 to 4 (`ingest/variant_features.py`
builds it), so the model scale is the score divided by 0.4 and the percentage is the score times 25. Trafficking loss
is built and scaled the same way and enters only the assay comparison. The LQT2 penetrance estimate is carried per 10
percentage points for reference and is never a predictor.

Spec: ANALYSIS_RULES.md, Peak tail current loss; Trafficking loss; Not used as predictors.
"""
from __future__ import annotations

from kcnh2_breakthrough.config import PEAK_TAIL_RAW_PER_10PCT, PERCENT_WT_PER_RAW_UNIT, TRAFFICKING_RAW_PER_10PCT

#: Penetrance (0-1) units per 10 percentage points.
PENETRANCE_PER_10_POINTS = 0.1

#: Variant-table column -> raw units per model unit (per 10 percentage points).
MODEL_UNITS = {"peak_tail": PEAK_TAIL_RAW_PER_10PCT, "traff_score": TRAFFICKING_RAW_PER_10PCT,
               "LQT2_penetrance_adj": PENETRANCE_PER_10_POINTS}


def current_loss_per_10pct(raw):
    """Peak tail current loss on the model scale (per 10 percentage points) from the 0-4 score."""
    return raw / PEAK_TAIL_RAW_PER_10PCT


def trafficking_loss_per_10pct(raw):
    """Trafficking loss on the model scale (per 10 percentage points) from the 0-4 score."""
    return raw / TRAFFICKING_RAW_PER_10PCT


def per_model_unit(column: str, raw):
    """A variant-table column on its model scale (see MODEL_UNITS)."""
    return raw / MODEL_UNITS[column]


def loss_percent(raw):
    """Loss as a percentage of the wild-type range (0-100) from the 0-4 score."""
    return raw * PERCENT_WT_PER_RAW_UNIT
