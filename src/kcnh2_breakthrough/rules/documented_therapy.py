"""Documented beta-blocker therapy.

Rule in force: follow-up counts only during documented beta-blocker therapy. At the USA site, treatment courses are
rebuilt from up to five dated regimen entries in date order: a named beta-blocker starts or continues a course, an
explicit untreated or no-beta-blocker entry ends it, and device-only entries ("ICD", "Pacing", "LCSD") do not end it,
because they often list only the new addition. At France, Italy and Japan, therapy is documented by a recorded age at
the start of beta-blocker therapy. A French start age taken from a second recorded beta-blocker is accepted; a start
imputed from the age at diagnosis is not, and such patients are not followed.

Spec: ANALYSIS_RULES.md, Documented beta-blocker therapy.
"""
from __future__ import annotations

import re
from typing import List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

#: USA regimen entries, as named in the processed site table and in the site workbook.
REGIMEN_SLOTS = ("first", "2nd", "3rd", "4th", "5th")
WORKBOOK_REGIMEN_SLOTS = ("First", "2nd", "3rd", "4th", "5th")

#: A named beta-blocker in a USA regimen entry.
BETA_BLOCKER = re.compile(r"(olol|alol)\b|\bbb\b", re.IGNORECASE)
#: A USA regimen entry that explicitly means "no beta-blocker" (untreated, intentional non-therapy, LCSD alone,
#: mexiletine alone or with other drugs that are not beta-blockers). Device-only entries do not match.
NO_BETA_BLOCKER = re.compile(
    r"^\s*(int|untreated|no treatment|lcsd monotherapy|mexiletine(\s*\+\s*(?![a-z]*lol\b|bb\b)[a-z]+)*)\s*$",
    re.IGNORECASE,
)
#: A beta-blocker named in a drug column of the French follow-up return (also the word "beta-blocker").
FRANCE_BETA_BLOCKER = re.compile(r"(olol|alol)\b|\bbb\b|\bbeta-?blockers?\b", re.IGNORECASE)
#: Treatment recorded in the French registry workbook (also "-ilol", "beta" or "bêta" and one brand name).
FRANCE_REGISTRY_TREATMENT = re.compile(r"(olol|alol|ilol)\b|\bbb\b|b[eé]ta|celectol", re.I)

Regimen = Tuple[pd.Timestamp, str]


def treatment_courses(regimens: Sequence[Regimen]) -> List[Tuple[pd.Timestamp, pd.Timestamp]]:
    """USA treatment courses (start, stop) from dated regimen entries, in date order.

    A beta-blocker entry starts a course (or continues an open one); an explicit no-beta-blocker entry ends an open
    course; any other entry (device only) changes nothing. An open course ends at ``pd.Timestamp.max``.
    Undated entries are ignored. Raises ValueError when a beta-blocker and a no-beta-blocker entry share a date.
    """
    courses, start = [], None
    dated = sorted((d, i, str(n).strip()) for i, (d, n) in enumerate(regimens) if pd.notna(d))
    for d in sorted({x[0] for x in dated}):
        same = [n for date, _, n in dated if date == d]
        if any(BETA_BLOCKER.search(n) for n in same) and any(NO_BETA_BLOCKER.search(n) for n in same):
            raise ValueError("Conflicting treatment states on the same date")
    for date, _, name in dated:
        if BETA_BLOCKER.search(name):
            if start is None:
                start = date
        elif NO_BETA_BLOCKER.search(name) and start is not None:
            courses.append((start, date))
            start = None
    if start is not None:
        courses.append((start, pd.Timestamp.max.normalize()))
    return courses


def first_beta_blocker(regimens: Sequence[Regimen]) -> Optional[int]:
    """Index of the first regimen entry, in slot order, that names a beta-blocker (None if none does)."""
    return next((i for i, (_, name) in enumerate(regimens) if BETA_BLOCKER.search(name)), None)


def first_stop_after(regimens: Sequence[Regimen], index: int, start: pd.Timestamp) -> Optional[pd.Timestamp]:
    """Date of the first explicit no-beta-blocker entry after entry `index` and after `start` (None if none)."""
    return next((d for d, n in regimens[index + 1:]
                 if pd.notna(d) and d > start and not BETA_BLOCKER.search(n) and NO_BETA_BLOCKER.search(n)), None)


def france_names_beta_blocker(values) -> bool:
    """True when any French drug-column value names a beta-blocker."""
    return any(isinstance(v, str) and bool(FRANCE_BETA_BLOCKER.search(v)) for v in values)


def france_other_beta_blocker_start(names_and_ages) -> float:
    """Earliest start age recorded for a beta-blocker among the further drugs of a French record (NaN if none).

    `names_and_ages` holds (drug name, start age) pairs of the second to fourth drug columns.
    """
    ages = [pd.to_numeric(age, errors="coerce") for name, age in names_and_ages
            if isinstance(name, str) and FRANCE_BETA_BLOCKER.search(name)]
    ages = [a for a in ages if pd.notna(a)]
    return min(ages) if ages else np.nan
