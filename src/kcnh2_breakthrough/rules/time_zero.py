"""Start of follow-up (time zero).

Rule in force: at the USA site, follow-up starts at the later of two dates: the start of the first documented
beta-blocker course that overlaps Mayo Clinic specialist follow-up, and the first Mayo Clinic specialist visit. At
France, Italy and Japan, follow-up starts at the recorded age at the start of beta-blocker therapy, which is taken as
the start of care at the site (the sites record no first-visit date). Time is in years: elapsed days divided by
365.25 at the USA site, the difference between recorded ages elsewhere.

Spec: ANALYSIS_RULES.md, Start of follow-up.
"""
from __future__ import annotations

from kcnh2_breakthrough.config import DAYS_PER_YEAR


def years(days):
    """Days (a number or a Series) as years: days / 365.25."""
    return days / DAYS_PER_YEAR


def usa_entry(course_start, first_visit):
    """USA start of follow-up: the later of the course start and the first specialist visit."""
    return max(course_start, first_visit)


def age_site_duration(start_age, end_age):
    """Follow-up at an age-coded site (France, Italy, Japan): end age minus start age, in years."""
    return end_age - start_age
