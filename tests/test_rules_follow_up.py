"""rules/follow_up.py: documented-treatment window, censoring at a stop (invented dates and ages)."""
import pandas as pd
import pytest

from kcnh2_breakthrough.rules import follow_up as F
from rule_helpers import D

W = F.documented_treatment_window


def test_start_day_event_is_indication_and_no_future_qtc():
    w = W([(D("2048-02-01"), D("2049-01-01"))],
          [(D("2048-02-01"), "Syncope", "1"), (D("2048-03-01"), "SCA", "2")],
          [(D("2048-01-15"), 450, "1"), (D("2048-02-02"), 510, "2")], D("2048-01-01"), D("2048-12-01"))
    assert w["entry"] == D("2048-02-01") and w["event_type"] == "SCA"
    assert w["qtc_baseline"] == 450 and not w["qtc_on_prescription"]
    assert w["qualifying_events_on_start_days"] == 1


def test_entry_is_the_later_of_course_start_and_first_visit():
    w = W([(D("2046-01-01"), D("2049-01-01"))], [], [], D("2048-01-01"), D("2048-12-01"))
    assert w["entry"] == D("2048-01-01") and w["treatment_clock_entry"] == pytest.approx(730 / 365.25)


def test_event_in_a_gap_does_not_reenter_and_the_stop_censors():
    courses = [(D("2048-01-01"), D("2048-03-01")), (D("2048-05-01"), D("2049-01-01"))]
    w = W(courses, [(D("2048-04-01"), "Syncope", "1")], [], D("2048-02-01"), D("2048-12-01"))
    assert w["event"] == 0 and w["event_ignore_stops"] == 1
    assert len(w["intervals"]) == 1 and w["exit"] == D("2048-03-01")


def test_restart_day_event_is_not_counted():
    courses = [(D("2046-01-01"), D("2047-01-01")), (D("2048-05-01"), D("2049-01-01"))]
    w = W(courses, [(D("2048-05-01"), "Syncope", "1")], [], D("2048-01-01"), D("2048-12-01"))
    assert w["entry"] == D("2048-05-01") and w["event"] == 0


def test_event_on_stop_day_counts_and_no_overlap_gives_none():
    w = W([(D("2048-01-01"), D("2048-03-01"))], [(D("2048-03-01"), "SCA", "1")], [], D("2048-02-01"), D("2048-12-01"))
    assert w["event"] == 1
    assert W([(D("2040-01-01"), D("2041-01-01"))], [], [], D("2048-01-01"), D("2048-12-01")) is None


def test_same_day_qtc_is_not_on_therapy():
    cs = [(D("2046-01-01"), D("2047-01-01")), (D("2048-01-01"), D("2049-01-01"))]
    for qdate in (D("2046-05-01"), D("2048-01-01")):
        w = W(cs, [], [(qdate, 450, "1")], D("2048-02-01"), D("2048-12-01"))
        assert not w["qtc_on_prescription"]


def test_age_coded_stop():
    assert F.stop_ends_follow_up(14.0, 20.0) and not F.stop_ends_follow_up(20.0, 20.0)
    assert not F.stop_ends_follow_up(None, 20.0) and not F.stop_ends_follow_up(14.0, float("nan"))
    assert F.years_to_stop(10.0, 14.0) == 4.0
    with pytest.raises(ValueError):
        F.years_to_stop(14.0, 14.0)


def test_implausible_duration():
    assert F.implausible_duration(pd.Series([75.0, 75.1])).tolist() == [False, True]
