"""rules/qtc.py: QTc source and limits (invented ECGs)."""
import numpy as np
import pandas as pd
import pytest

from kcnh2_breakthrough.rules import qtc as Q
from rule_helpers import D


@pytest.mark.parametrize("value,usable", [(1000, True), (1000.5, False), (300, True), (np.nan, False)])
def test_usable_ecg_needs_a_date_and_at_most_1000_ms(value, usable):
    assert bool(Q.usable_ecg(D("2096-01-01"), value)) is usable
    assert bool(Q.usable_ecg(pd.NaT, 450)) is False


def test_entry_ecg_is_the_latest_on_or_before_entry():
    ecgs = [(D("2096-01-01"), 450.0, "1st"), (D("2096-06-01"), 470.0, "2nd"), (D("2096-06-02"), 520.0, "3rd")]
    assert Q.entry_ecg(ecgs, D("2096-06-01"))[1] == 470.0          # same-day ECG counts
    assert Q.entry_ecg(ecgs, D("2095-01-01")) is Q.NO_ECG          # no ECG after entry is used


@pytest.mark.parametrize("ms,model", [(299, 30.0), (300, 30.0), (450, 45.0), (600, 60.0), (601, 60.0)])
def test_per_10ms_limits(ms, model):
    assert Q.per_10ms(ms) == model
    assert Q.per_10ms(pd.Series([ms])).iloc[0] == model


def test_clean_ms_sets_entry_errors_missing_and_limits_the_rest():
    cleaned, implausible, below, above = Q.clean_ms(pd.Series([1001.0, 1000.0, 250.0, 450.0, np.nan]))
    assert implausible.tolist() == [True, False, False, False, False]
    assert below.tolist() == [False, False, True, False, False] and above.tolist() == [False, True, False, False, False]
    assert np.isnan(cleaned[0]) and cleaned[1:4].tolist() == [600.0, 300.0, 450.0]


def test_treatment_cohort_qtc():
    ecgs = [(D("2057-01-15"), 480.0), (D("2060-01-15"), 495.0)]
    out = Q.treatment_cohort_qtc(ecgs, D("2057-06-15"), D("2059-01-15"), True, None)
    assert out["qtc_onbb"] == 495.0                                   # after the event, still on treatment
    assert out["qtc_all"] == 480.0 and out["qtc_all_source"] == "pre_treatment"
    out = Q.treatment_cohort_qtc([(D("2057-06-15"), 520.0)], D("2057-06-15"), D("2059-01-15"), False, None)
    assert np.isnan(out["qtc_onbb"]) and out["qtc_all_source"] == "pre_treatment"   # same day = baseline ECG
    out = Q.treatment_cohort_qtc([(D("2058-06-01"), 470.0)], D("2057-06-15"), D("2059-01-15"), False, D("2058-01-01"))
    assert np.isnan(out["qtc_onbb"]) and out["qtc_all_source"] == "after_bb_stop"
