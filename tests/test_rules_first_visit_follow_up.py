"""rules/first_visit_follow_up.py: the earlier USA definition (first visit to last visit, any treatment)."""
import pandas as pd
import pytest

from kcnh2_breakthrough.rules.first_visit_follow_up import first_visit_rows


def row(first_starts=None, **overrides):
    r = {"MAYOID": "TEST", "Sex": "Female", "First Date MJA Visit ": "2038-01-01",
         "Last Date Mayo Followup": "2043-01-01", "First Treatment (name)": "INT",
         "1st QTc": 490, "1st QTc Date": "2038-01-01"}
    r.update(overrides)
    return first_visit_rows(pd.DataFrame([r]), {}, first_starts or {}).iloc[0]


def test_prior_and_same_day_events_do_not_hide_recurrence():
    r = row(**{"1st Event Date": "2028-01-01", "2nd Event Date": "2038-01-01",
               "7th Event Date": "2040-01-01", "7th Event Type": "ICD shock"})
    assert r.event == 1 and r.event_slot == "7th" and r.prior_event == 1
    assert r.same_day_events == 1 and r.duration == 730 / 365.25


def test_event_on_the_first_start_day_is_set_aside():
    r = row({"TEST": pd.Timestamp("2039-01-01")}, **{"1st Event Date": "2039-01-01", "2nd Event Date": "2040-01-01"})
    assert r.index_events_not_counted == 1 and r.event_date == pd.Timestamp("2040-01-01")


def test_never_bb_and_prior_seizure_are_eligible_but_not_new_events():
    r = row(**{"1st Event Date": "2037-01-01", "1st Event Type": "Seizure"})
    assert not r.ever_bb and r.exclusion == "" and r.event == 0 and r.prior_event == 1


def test_seizure_after_entry_is_kept_even_after_bb_stop():
    r = row(**{"First Treatment (name)": "Nadolol", "2nd Treatment (name)": "INT",
               "2nd Treatment Start Date": "2039-01-01", "1st Event Date": "2040-01-01",
               "1st Event Type": "Seizure"})
    assert r.event == 1 and r.event_type == "Seizure"


def test_qtc_after_event_is_not_baseline_or_delayed_entry():
    r = row(**{"1st QTc Date": "2040-02-01", "1st Event Date": "2040-01-01"})
    assert pd.isna(r.qtc_baseline) and pd.isna(r.delayed_entry)


def test_delayed_entry_requires_positive_at_risk_time():
    r = row(**{"1st QTc Date": "2039-01-01", "1st Event Date": "2040-01-01"})
    assert pd.isna(r.qtc_baseline) and r.delayed_entry == 365 / 365.25 and r.duration > r.delayed_entry


def test_zero_followup_and_out_of_window_data():
    assert row(**{"Last Date Mayo Followup": "2038-01-01"}).exclusion == "no positive Mayo follow-up"
    with pytest.raises(ValueError, match="after recorded"):
        row(**{"1st Event Date": "2044-01-01"})
    with pytest.raises(ValueError, match="Unresolved date"):
        row(**{"1st Event Date": "unknown"})
