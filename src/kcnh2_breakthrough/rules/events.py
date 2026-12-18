"""Breakthrough event.

Rule in force: the outcome is the first site-reported cardiac event during beta-blocker therapy: syncope, seizure,
aborted cardiac arrest, ventricular arrhythmia including torsades de pointes, ICD shock, or sudden death. At the USA
site it is the earliest of up to 18 dated event entries after the start of follow-up, of any recorded type. In Italy it
is the first cardiac event recorded on therapy. In Japan it is the earlier of the age at the first event after the
start of therapy and the age at the first appropriate ICD shock (`ingest/japan.py`). In France it is the event on
therapy recorded in the returned record. Seizures count. Events were reported by the sites and not adjudicated.

The event-type classes below serve only the severe-event sensitivity analysis.

Spec: ANALYSIS_RULES.md, Breakthrough event.
"""
from __future__ import annotations

import re

#: The 18 dated event entries of the USA site (column prefixes "1st" to "18th").
EVENT_SLOTS = ("1st", "2nd", "3rd") + tuple(f"{i}th" for i in range(4, 19))


def event_class(label) -> str:
    """Class of a recorded USA event label for the severe-event sensitivity analysis: 'strict' (cardiac arrest,
    sudden death, ventricular fibrillation), 'ambiguous_ventricular' (shock, storm, torsades), 'nonsevere' (syncope,
    seizure) or 'unknown'.
    """
    text = str(label).strip().lower()
    if re.search(r'\b(sca|aca|scd|vf)\b|cardiac arrest|sudden cardiac death', text):
        return 'strict'
    if re.search(r'shock|storm|tdp', text):
        return 'ambiguous_ventricular'
    if re.search(r'syncope|seizure', text):
        return 'nonsevere'
    return 'unknown'
