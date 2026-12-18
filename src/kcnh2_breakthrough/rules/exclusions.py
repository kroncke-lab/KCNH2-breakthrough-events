"""Exclusion codes of the treatment cohort.

Rule in force: every source row of the treatment cohort (step 02) is either followed or carries exactly one code, in
this order, so that a duplicate with no beta-blocker start is E1. Codes are assigned from the exclusion reason
recorded by the rule that excluded the row; a reason without a code stops the build.

Spec: ANALYSIS_RULES.md, Sites and analysed populations (Figure S1).
"""
from __future__ import annotations

from typing import Optional

EXCLUSION_CODES = {
    "E1": "never on a beta-blocker",
    "E2": "beta-blocker not documented",
    "E3": "duplicate record",
    "E4": "pathogenic variant in another LQTS gene",
    "E5": "not a KCNH2 carrier",
    "E6": "no follow-up after beta-blocker start",
    "E7": "event or last follow-up in the beta-blocker start year",
}

# Reason-text prefix -> code. The rules write these reasons (see `exclusion_code`).
_PREFIXES = [("never on a beta-blocker", "E1"), ("untreated", "E1"),
             ("beta-blocker start", "E2"), ("beta-blocker not documented", "E2"), ("duplicate", "E3"),
             ("pathogenic variant in another", "E4"), ("site cell note", "E5"),
             ("no follow-up", "E6"), ("end of follow-up missing", "E6"),
             ("event or last follow-up in the beta-blocker start year", "E7")]


def exclusion_code(reason: object) -> Optional[str]:
    """Code of an exclusion reason (None when there is no reason). Raises ValueError for a reason without a code."""
    if not isinstance(reason, str) or not reason.strip():
        return None
    r = reason.strip().lower()
    for prefix, code in _PREFIXES:
        if r.startswith(prefix):
            return code
    raise ValueError(f"exclusion reason without a code: {reason!r}")
