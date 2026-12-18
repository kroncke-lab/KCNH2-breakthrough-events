"""Events on the day therapy starts (index-event rule).

Rule in force: an event on the day beta-blocker therapy starts is the indication for treatment, not an outcome. At
the USA site, where events and treatments are dated, such an event is not counted, including an event on the start
date of a later course, and the patient is followed forward. At France, Italy and Japan, where events are recorded as
ages in whole years, a patient whose event, documented stop or last follow-up falls in the year therapy started has
no observable time on therapy and is excluded (exclusion code E7); removing only the events would select on the
outcome.

Two intermediate cohorts apply the dated rule more narrowly; each says so where it is used:
- the treatment cohort (step 02) counts USA events strictly after the first beta-blocker regimen start;
- the first-visit cohort (step 04) drops USA events on the first beta-blocker start date only.

Spec: ANALYSIS_RULES.md, Events on the day therapy starts.
"""
from __future__ import annotations

from typing import Iterable, List

import pandas as pd

START_YEAR_EXCLUSION = ("event or last follow-up in the beta-blocker start year (no on-treatment time; an event "
                        "there is the indication for starting the beta-blocker, not a breakthrough)")


def countable_events(events: Iterable[tuple], entry, last, course_starts: Iterable[pd.Timestamp]) -> List[tuple]:
    """USA events (date first) after `entry` and up to `last`, leaving out events on any course start date; sorted."""
    starts = {s.normalize() for s in course_starts}
    return sorted(e for e in events if entry < e[0] <= last and e[0].normalize() not in starts)


def events_on_start_days(events: Iterable[tuple], entry, last, course_starts: Iterable[pd.Timestamp]) -> int:
    """Number of USA events from `entry` to `last` that fall on a course start date (not counted as outcomes)."""
    starts = {s.normalize() for s in course_starts}
    return sum(entry <= e[0] <= last and e[0].normalize() in starts for e in events)


def events_after_start(events: Iterable[tuple], start) -> List[tuple]:
    """USA events strictly after `start` (the treatment-cohort reading of the rule), sorted by date."""
    return sorted((e for e in events if e[0] > start), key=lambda e: e[0])


def events_on_day(events: List[tuple], day) -> List[tuple]:
    """Events on calendar day `day` (the first-visit-cohort reading: the first beta-blocker start date only)."""
    if day is None or pd.isna(day):
        return []
    return [e for e in events if e[0].normalize() == pd.Timestamp(day).normalize()]


def start_year_tie(duration: pd.Series, start_age: pd.Series, excluded: pd.Series) -> pd.Series:
    """Age-coded records whose event or last follow-up falls in the start year: zero whole-year duration, a recorded
    start age and no earlier exclusion. These records are excluded (E7).
    """
    return duration.eq(0) & ~excluded & start_age.notna()
