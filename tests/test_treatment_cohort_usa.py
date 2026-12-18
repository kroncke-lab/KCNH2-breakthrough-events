"""dataset/treatment_cohort.usa_rows: USA rows of the treatment cohort (invented records)."""
import numpy as np
import pandas as pd
import pytest

from kcnh2_breakthrough.dataset.treatment_cohort import usa_rows
from kcnh2_breakthrough.rules.events import EVENT_SLOTS


def _usa_row(**kw):
    base = {"mayoid": "SYN-USA-01", "date_of_birth": "2026-01-15", "last_date_mayo_followup": "2068-01-15"}
    base.update(kw)
    return pd.DataFrame([base])


def test_reads_event_slots_beyond_six():
    kw = {f"{k}_event_date": f"199{i}-01-01" for i, k in enumerate(EVENT_SLOTS[:6])}
    kw.update({"first_treatment_name": "Atenolol", "first_treatment_start_date": "2057-01-15",
               "7th_event_date": "2058-01-15", "7th_event_type_syncope_seizure_sca": "SCA"})
    d = usa_rows(_usa_row(**kw), date_corrections={}).iloc[0]
    assert d["had_event_on_bblockers"] == 1 and d["v2_event_date"] == pd.Timestamp("2058-01-15")
    assert d["duration_bblock_to_event_censoring"] == pytest.approx(365 / 365.25)


def test_never_on_beta_blocker_is_excluded():
    d = usa_rows(_usa_row(first_treatment_name="INT", first_treatment_start_date="2057-01-15",
                          **{"1st_event_date": "2059-01-15"}), date_corrections={}).iloc[0]
    assert d["v2_exclusion_reason"].startswith("never on a beta-blocker")


def test_start_is_first_beta_blocker_regimen_and_same_day_event_is_not_counted():
    d = usa_rows(_usa_row(first_treatment_name="INT", first_treatment_start_date="2056-03-01",
                          **{"2nd_treatment_name": "Nadolol", "2nd_treatment_start_date": "2057-06-15",
                             "1st_event_date": "2057-06-15"}), date_corrections={}).iloc[0]
    assert d["v2_bb_start_date"] == pd.Timestamp("2057-06-15") and d["had_event_on_bblockers"] == 0


def test_documented_stop_censors_the_on_treatment_outcome():
    d = usa_rows(_usa_row(first_treatment_name="Nadolol", first_treatment_start_date="2057-01-15",
                          **{"2nd_treatment_name": "Untreated", "2nd_treatment_start_date": "2061-01-15",
                             "1st_event_date": "2064-01-15"}), date_corrections={}).iloc[0]
    assert d["had_event_on_bblockers"] == 1 and d["event_on_tx"] == 0
    assert d["duration_on_tx"] == pytest.approx((pd.Timestamp("2061-01-15") - pd.Timestamp("2057-01-15")).days / 365.25)


def test_date_correction_guard_rejects_changed_raw():
    corr = {("SYN-USA-01", "1st_event_date"): ("2061-01-01", "2061-02-01", "test")}
    with pytest.raises(ValueError):
        usa_rows(_usa_row(first_treatment_name="Nadolol", first_treatment_start_date="2057-06-15",
                          **{"1st_event_date": "2062-01-01"}), date_corrections=corr)


def test_qtc_columns():
    kw = {"first_treatment_name": "Nadolol", "first_treatment_start_date": "2057-06-15",
          "1st_qtc_date": "2057-06-15", "1st_qtc": "520", "2nd_qtc_date": "2058-01-15", "2nd_qtc": "470"}
    assert usa_rows(_usa_row(**kw), date_corrections={}).iloc[0]["qtc_onbb"] == 470
    kw.pop("2nd_qtc_date"); kw.pop("2nd_qtc")
    d = usa_rows(_usa_row(**kw), date_corrections={}).iloc[0]
    assert np.isnan(d["qtc_onbb"]) and d["qtc_all"] == 520 and d["qtc_all_source"] == "pre_treatment"
