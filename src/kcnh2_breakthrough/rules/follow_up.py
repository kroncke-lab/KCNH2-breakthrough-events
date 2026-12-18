"""End of follow-up and censoring; the USA documented-treatment window.

Rule in force: follow-up ends at the first breakthrough event, at a documented stop of beta-blocker therapy, or at
the last follow-up, whichever comes first. At the USA site an event dated on the day a course stops is counted. At
the other sites a recorded stop age ends follow-up; a later drug entry that reads "none" is not a documented stop. A
last follow-up or stop on or before the start of follow-up gives no follow-up time. Follow-up longer than 75 years
is a data error.

`documented_treatment_window` assembles the USA window from the rules of the other modules: the first documented
course that overlaps specialist follow-up (`documented_therapy`), its start (`time_zero`), the events it counts
(`index_event`), the end above and the entry ECG (`qtc`). It selects the course without looking at outcomes.

Spec: ANALYSIS_RULES.md, End of follow-up and censoring; Start of follow-up; Events on the day therapy starts.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from kcnh2_breakthrough.config import MAX_PLAUSIBLE_FOLLOWUP_YEARS
from kcnh2_breakthrough.rules import index_event, qtc, time_zero

def documented_treatment_window(courses, events, ecgs, visit, last):
    """USA follow-up window during documented therapy, or None when no course overlaps specialist follow-up.

    `courses` are (start, stop) pairs (`documented_therapy.treatment_courses`), `events` (date, type, slot) tuples,
    `ecgs` (date, QTc, slot) tuples, `visit` the first specialist visit and `last` the last follow-up. The window
    starts at the later of the course start and the visit, counts events after that and not on any course start
    date, and ends at the first event, the course stop or the last follow-up. The columns ending in
    `_ignore_stops` continue past the stop (sensitivity analysis).
    """
    overlapping = [(a, b) for a, b in courses if max(a, visit) < min(b, last)]
    if not overlapping:
        return None
    a, b = overlapping[0]
    entry = time_zero.usa_entry(a, visit)
    course_starts = [s for s, _ in courses]
    after = index_event.countable_events(events, entry, last, course_starts)
    first = after[0] if after else None
    full_end = first[0] if first else last
    end = min(full_end, b)
    q = qtc.entry_ecg(ecgs, entry)
    on = pd.notna(q[0]) and a < q[0] <= min(b, entry)
    intervals = []
    for s, stop in overlapping:
        left, right = max(s, entry), min(stop, full_end)
        if left < right:
            intervals.append((left, right, int(first is not None and right == first[0])))
    return dict(entry=entry, exit=end, course_start=a, course_stop=b, qtc_date=q[0],
                qtc_baseline=q[1], qtc_on_prescription=on,
                qtc_lag_days=(entry-q[0]).days if pd.notna(q[0]) else np.nan,
                duration=time_zero.years((end-entry).days), event=int(first is not None and first[0] <= b),
                event_type=first[1] if first is not None and first[0] <= b else "",
                duration_ignore_stops=time_zero.years((full_end-entry).days), event_ignore_stops=int(first is not None),
                treatment_clock_entry=time_zero.years((entry-a).days), intervals=intervals,
                qualifying_events_on_start_days=index_event.events_on_start_days(events, entry, last, course_starts),
                courses_during_followup=len(overlapping))


def stop_ends_follow_up(stop_age, end_age) -> bool:
    """True when an age-coded documented stop falls before the end of follow-up."""
    return stop_age is not None and not pd.isna(end_age) and stop_age < end_age


def years_to_stop(start_age, stop_age) -> float:
    """On-treatment years from the start age to a documented stop age. A stop on or before the start leaves no
    on-treatment time; it is not resolved here (decide under the index-event rule) and stops the build."""
    d = stop_age - start_age
    if not d > 0:
        raise ValueError("documented stop on or before the start of follow-up at an age-coded site")
    return d


def implausible_duration(duration: pd.Series) -> pd.Series:
    """Follow-up longer than 75 years (data error)."""
    return duration > MAX_PLAUSIBLE_FOLLOWUP_YEARS
