"""QTc: source per site and limits.

Rule in force: at France, Italy and Japan the QTc is the value recorded during beta-blocker therapy (no measurement
dates). At the USA site the QTc is from the latest dated ECG on or before the start of follow-up; an ECG counts only
when both its date and its QTc are recorded. No ECG after the start of follow-up is used. Values above 1,000 ms are
treated as missing; the remaining values are limited to 300-600 ms and enter the models per 10 ms.

The treatment cohort (step 02) also records, for the USA rows, the first ECG during therapy (`treatment_cohort_qtc`);
the analysis replaces it with the entry ECG of the documented-treatment window (step 05).

Spec: ANALYSIS_RULES.md, QTc.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from kcnh2_breakthrough.config import QTC_IMPLAUSIBLE_ABOVE_MS, QTC_MAX_MS, QTC_MIN_MS, QTC_UNIT_MS

#: The seven dated ECG entries of the USA site (column prefixes "1st" to "7th").
ECG_SLOTS = ("1st", "2nd", "3rd", "4th", "5th", "6th", "7th")
NO_ECG = (pd.NaT, np.nan, "")


def usable_ecg(date, value) -> bool:
    """True when a USA ECG has a date and a QTc of at most 1,000 ms (higher values are entry errors)."""
    return pd.notna(date) and pd.notna(value) and value <= QTC_IMPLAUSIBLE_ABOVE_MS


def entry_ecg(ecgs, entry, empty=NO_ECG):
    """Latest ECG (date first) on or before `entry`; `empty` when there is none."""
    baseline = sorted(q for q in ecgs if q[0] <= entry)
    return baseline[-1] if baseline else empty


def per_10ms(qtc_ms):
    """QTc limited to 300-600 ms, in units of 10 ms (a number, an array or a Series)."""
    if isinstance(qtc_ms, pd.Series):
        return qtc_ms.clip(QTC_MIN_MS, QTC_MAX_MS) / QTC_UNIT_MS
    return np.clip(qtc_ms, QTC_MIN_MS, QTC_MAX_MS) / QTC_UNIT_MS


def clean_ms(qtc_ms: pd.Series):
    """Cleaned QTc in ms: values above 1,000 ms set to missing, the rest limited to 300-600 ms.

    Returns (cleaned, implausible, below, above): the cleaned Series and the masks of the values set to missing,
    raised to 300 ms and lowered to 600 ms.
    """
    cleaned = qtc_ms.copy()
    implausible = cleaned > QTC_IMPLAUSIBLE_ABOVE_MS
    if implausible.any():
        cleaned[implausible] = np.nan
    low, high = float(QTC_MIN_MS), float(QTC_MAX_MS)
    below, above = cleaned < low, cleaned > high
    return cleaned.clip(lower=low, upper=high), implausible, below, above


def treatment_cohort_qtc(ecgs, bb_start, end, had_event: bool, stop) -> dict:
    """USA QTc columns of the treatment cohort (step 02) from dated ECGs (date, QTc), sorted by date.

    ``qtc_onbb``: the first ECG after the beta-blocker start (a same-day ECG is the baseline ECG) and before the event
    or on or before the last follow-up; when follow-up stops at a documented stop, the ECGs up to that stop. Failing
    that, the first ECG after the event while still on a beta-blocker. ``qtc_all``: that ECG, else the latest
    pre-treatment ECG, else the first ECG after the start (source 'after_bb_stop' or 'on_bb_after_event').
    """
    stopped = stop is not None and stop < end
    if stopped:
        on_pre = [e for e in ecgs if bb_start < e[0] <= stop]
    else:
        on_pre = [e for e in ecgs if e[0] > bb_start and (e[0] < end if had_event else e[0] <= end)]
    pre_tx = [e for e in ecgs if e[0] <= bb_start]
    on_post = [e for e in ecgs if e[0] > bb_start and e not in on_pre]
    on_post_bb = [e for e in on_post if not stopped and (stop is None or e[0] <= stop)]
    onbb = on_pre[0] if on_pre else (on_post_bb[0] if on_post_bb else None)
    out = dict(qtc_onbb=onbb[1] if onbb else np.nan, qtc_onbb_date=onbb[0] if onbb else pd.NaT)
    if on_pre:
        out.update(qtc_all=on_pre[0][1], qtc_all_source="on_bb_before_end", qtc_all_date=on_pre[0][0])
    elif pre_tx:
        out.update(qtc_all=pre_tx[-1][1], qtc_all_source="pre_treatment", qtc_all_date=pre_tx[-1][0])
    elif on_post:
        out.update(qtc_all=on_post[0][1], qtc_all_source="after_bb_stop" if stopped else "on_bb_after_event",
                   qtc_all_date=on_post[0][0])
    else:
        out.update(qtc_all=np.nan, qtc_all_source="none", qtc_all_date=pd.NaT)
    return out
