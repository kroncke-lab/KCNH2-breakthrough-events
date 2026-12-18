"""Record-level corrections from the private registry.

Rule in force: a source value is changed only by a registry entry that names the record, the field, the value as
entered at the site and the value used, with a reason (dated entries fixed where one reading is clearly intended; ages
typed as text; QTc typed as text; duplicate records; documented stops; site notes). Before an entry is applied, the
source cell must still hold the value as entered; otherwise the build stops. The registry is private
(`private_registry.py`); runs report it only as counts by category and site.

Spec: ANALYSIS_RULES.md, Additional variants and unresolved variant identity; QTc; Documented beta-blocker therapy.
"""
from __future__ import annotations

import re
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from kcnh2_breakthrough import private_registry
from kcnh2_breakthrough.config import DAYS_PER_YEAR
from kcnh2_breakthrough.rules.variant_labels import japan_protein_from_text

#: Japanese centre whose records give way when another centre reuses the same study ID.
JAPAN_SECOND_CENTRE = "Shiga-new"


def tables():
    """The registry tables of the active registry (loaded once)."""
    return private_registry.tables(year_days=DAYS_PER_YEAR)


def matches_source(raw: object, expected: str) -> bool:
    """True when a processed source cell still holds the value as entered (whole value or its first word)."""
    s = "" if raw is None or (isinstance(raw, float) and np.isnan(raw)) else str(raw).strip()
    return s == expected or s.split(" ")[0] == expected.split(" ")[0]


def workbook_date(row: pd.Series, column: str, record_id) -> pd.Timestamp:
    """Date in a USA workbook cell, with the registry correction applied when the cell holds the recorded source value.

    Raises ValueError when a corrected cell no longer holds its source value, or when a non-empty cell is not a date.
    """
    value = row.get(column)
    key = re.sub(r"[^a-z0-9]+", "_", column.lower()).strip("_")
    fix = tables().USA_DATE_CORRECTIONS.get((record_id, key))
    if fix:
        if str(value).strip() != fix[0] and str(value).split()[0] != fix[0].split()[0]:
            raise ValueError(f"Source changed at {record_id}, {column}")
        value = fix[1]
    date = pd.to_datetime(value, errors="coerce")
    if pd.isna(date) and pd.notna(value) and str(value).strip():
        raise ValueError(f"Unresolved date at {record_id}, {column}")
    return date


def prepare_japan(japan: pd.DataFrame, ref: Dict[int, str]) -> Tuple[pd.DataFrame, List[dict]]:
    """Japanese records before harmonisation, with the record-level rules applied; returns (frame, change log).

    In order: true cross-centre duplicates dropped; the protein change taken from the free-text field when the protein
    field is blank; study IDs reused by another centre made unique (the second centre's record gets a suffix); QTc
    typed as text in the baseline column read as the QTc on therapy; site-noted exclusions recorded in `_exclusion`;
    on-therapy QTc (`_qtc_on_treatment`), any QTc (`_qtc_any`) and documented stop ages (`_stop_age`) attached.
    """
    reg = tables()
    j = japan.copy()
    log: List[dict] = []
    centre = j["center_study"].astype(str).str.strip()
    sid = j["id"].astype(str).str.strip()

    drop = pd.Series(False, index=j.index)
    for (c, i), why in reg.JAPAN_DROP_DUPLICATES.items():
        m = centre.eq(c) & sid.eq(i)
        if m.sum() != 1:
            raise ValueError(f"Japan duplicate {(c, i)} matched {int(m.sum())} rows")
        drop |= m
        log.append(dict(cohort="japan", patient_id=i, change="dropped row", detail=why))
    j = j[~drop].copy()
    centre, sid = centre[j.index], sid[j.index]

    blank = j["protein"].isna() | j["protein"].astype(str).str.strip().eq("")
    for idx in j.index[blank]:
        v, note = japan_protein_from_text(j.at[idx, "variant"], ref)
        if v:
            j.at[idx, "protein"] = v
            log.append(dict(cohort="japan", patient_id=sid[idx], change="variant from Variant text",
                            detail=f"{j.at[idx, 'variant']!r} -> {v} ({note})"))

    multi = sid.groupby(sid).transform(lambda s: centre[s.index].nunique() > 1)
    j["_unique_id"] = sid
    for i in sorted(set(sid[multi])):
        rows = j.index[sid.eq(i)]
        keep = next((r for r in rows if centre[r] != JAPAN_SECOND_CENTRE), rows[0])
        for r in rows:
            if r != keep:
                new = f"{i}-{centre[r].lower().replace(' ', '')}"
                j.at[r, "_unique_id"] = new
                log.append(dict(cohort="japan", patient_id=i, change="patient_id made unique",
                                detail=f"{centre[r]} row -> {new} (ID also used by {centre[keep]})"))
    j["id"] = j["_unique_id"]

    for (c, i), (col, raw, val, why) in reg.JAPAN_QTC_TEXT.items():
        m = centre.eq(c) & sid.eq(i)
        if m.sum() != 1 or not matches_source(j.loc[m, col].iloc[0], raw):
            raise ValueError(f"Japan QTc fix {(c, i)} did not match")
        j.loc[m, "qtc_on_beta_blocker"] = val
        j.loc[m, "QTc"] = val
        log.append(dict(cohort="japan", patient_id=i, change="QTc parsed", detail=f"{col}={raw!r} -> on-BB QTc {val} ({why})"))

    j["_centre"] = centre
    j["_exclusion"] = None
    for (c, i), why in reg.JAPAN_EXCLUDE.items():
        m = centre.eq(c) & sid.eq(i)
        if m.sum() != 1:
            raise ValueError(f"Japan exclusion {(c, i)} matched {int(m.sum())} rows")
        j.loc[m, "_exclusion"] = why
        log.append(dict(cohort="japan", patient_id=i, change="excluded", detail=why))
    j["_qtc_on_treatment"] = pd.to_numeric(j["qtc_on_beta_blocker"], errors="coerce")
    j["_qtc_any"] = pd.to_numeric(j["QTc"], errors="coerce")
    j["_stop_age"] = np.nan
    for (c, i), (age, why) in reg.JAPAN_BB_STOP_AGE.items():
        m = centre.eq(c) & sid.eq(i)
        j.loc[m, "_stop_age"] = age
    return j, log
