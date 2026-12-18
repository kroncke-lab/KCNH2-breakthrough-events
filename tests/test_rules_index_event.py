"""rules/index_event.py: events on the day therapy starts (invented dates and ages)."""
import pandas as pd

from kcnh2_breakthrough.rules import index_event as R
from rule_helpers import D


def test_event_on_first_or_later_course_start_is_not_counted():
    events = [(D("2048-02-01"), "Syncope", "1st"), (D("2048-05-01"), "Syncope", "2nd"),
              (D("2048-07-01"), "SCA", "3rd")]
    starts = [D("2048-02-01"), D("2048-05-01")]
    counted = R.countable_events(events, D("2048-02-01"), D("2048-12-01"), starts)
    assert [e[1] for e in counted] == ["SCA"]
    assert R.events_on_start_days(events, D("2048-02-01"), D("2048-12-01"), starts) == 2


def test_event_at_last_follow_up_counts_and_after_it_does_not():
    events = [(D("2048-12-01"), "SCA", "1st"), (D("2048-12-02"), "SCA", "2nd")]
    assert len(R.countable_events(events, D("2048-01-01"), D("2048-12-01"), [D("2048-01-01")])) == 1


def test_treatment_cohort_reading_counts_strictly_after_the_start():
    events = [(D("2048-03-01"), "b", "2nd"), (D("2048-01-01"), "a", "1st"), (D("2048-02-01"), "c", "3rd")]
    assert [e[1] for e in R.events_after_start(events, D("2048-01-01"))] == ["c", "b"]


def test_first_visit_reading_sets_aside_the_first_start_day_only():
    events = [(D("2048-02-01 10:00"), "x", "1st"), (D("2048-03-01"), "y", "2nd")]
    assert R.events_on_day(events, D("2048-02-01")) == [events[0]]
    assert R.events_on_day(events, None) == [] and R.events_on_day(events, pd.NaT) == []


def test_whole_year_ages_in_the_start_year_are_ties():
    duration = pd.Series([0.0, 0.0, 1.0, 0.0])
    start = pd.Series([12.0, None, 12.0, 15.0])
    excluded = pd.Series([False, False, False, True])
    assert R.start_year_tie(duration, start, excluded).tolist() == [True, False, False, False]
    assert R.START_YEAR_EXCLUSION.startswith("event or last follow-up in the beta-blocker start year")
