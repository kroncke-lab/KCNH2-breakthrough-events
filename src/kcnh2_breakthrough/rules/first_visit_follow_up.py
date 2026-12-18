"""USA follow-up from the first specialist visit, whatever the treatment (earlier definition).

Earlier rule, kept for the first-visit cohort (step 04) and the Figure S4 row "Mayo Clinic follow-up from first
visit, any treatment". It differs from the rule in force (`follow_up.documented_treatment_window`) in that follow-up
runs from the first visit to the last visit whether or not therapy was documented, and only events on the first
beta-blocker start date are set aside as index events.

Within that definition: events after the first visit and up to the last follow-up count, of any recorded type
(seizures included); the QTc is the latest dated ECG on or before the visit (`qtc.entry_ecg`); a delayed-entry
variant takes the first later ECG when none precedes the visit; events before the visit are history (`prior_event`),
not grounds for exclusion. Carriers with a pathogenic variant in another gene, or listed in the registry table of
USA exclusions, are excluded.

Spec: ANALYSIS_RULES.md, Sensitivity analyses (row "Mayo Clinic follow-up from first visit, any treatment").
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from kcnh2_breakthrough.rules import documented_therapy, events as event_rules, index_event, qtc, time_zero
from kcnh2_breakthrough.rules.record_corrections import tables, workbook_date


def first_visit_rows(raw: pd.DataFrame, extra_exclusions, first_start_dates) -> pd.DataFrame:
    """One row per USA workbook row with the first-visit follow-up, events, QTc and exclusion reasons.

    `extra_exclusions` maps a record to (reason, evidence) (registry table of USA exclusions); `first_start_dates`
    maps a record to its first beta-blocker start date, whose events are index events and are not counted
    (`index_events_not_counted`).
    """
    second_gene = tables().SECOND_GENE_PATHOGENIC
    raw = raw.copy()
    raw.columns = [str(c).strip() for c in raw.columns]
    if raw.MAYOID.isna().any() or raw.MAYOID.duplicated().any():
        raise ValueError("Mayo IDs must be present and unique")
    rows = []
    for excel_row, (_, r) in enumerate(raw.iterrows(), start=2):
        pid = str(r.MAYOID).strip()

        def date(column):
            return workbook_date(r, column, pid)

        start, last = date("First Date MJA Visit"), date("Last Date Mayo Followup")
        events, ecgs = [], []
        for slot in event_rules.EVENT_SLOTS:
            d = date(f"{slot} Event Date")
            type_col = next((c for c in raw if c.startswith(f"{slot} Event Type")), None)
            if pd.notna(d):
                events.append((d, slot, r.get(type_col)))
        for slot in qtc.ECG_SLOTS:
            d = date(f"{slot} QTc Date")
            q = pd.to_numeric(r.get(f"{slot} QTc"), errors="coerce")
            if qtc.usable_ecg(d, q):
                ecgs.append((d, float(q), slot))
        events.sort()
        ecgs.sort()
        if pd.notna(last) and any(d > last for d, _, _ in events):
            raise ValueError(f"{pid}: event after recorded last Mayo follow-up")
        after = [e for e in events if pd.notna(start) and pd.notna(last) and start < e[0] <= last]
        index_events = index_event.events_on_day(after, first_start_dates.get(pid))
        if index_events:
            after = [e for e in after if e not in index_events]
        event = after[0] if after else None
        end = event[0] if event else last
        q = qtc.entry_ecg(ecgs, start) if pd.notna(start) else qtc.NO_ECG
        has_entry_ecg = pd.notna(q[0])
        later = [e for e in ecgs if pd.notna(start) and pd.notna(end) and start < e[0]
                 and (e[0] < end if event else e[0] <= end)]
        delayed = q if has_entry_ecg else later[0] if later else qtc.NO_ECG
        reasons = []
        if ("usa", pid) in second_gene:
            reasons.append("pathogenic second-gene variant")
        if extra_exclusions and pid in extra_exclusions and extra_exclusions[pid][0] not in reasons:
            reasons.append(extra_exclusions[pid][0])
        if pd.isna(start) or pd.isna(last):
            reasons.append("missing Mayo observation date")
        elif last <= start:
            reasons.append("no positive Mayo follow-up")
        tx_columns = [c for c in raw if c.endswith("Treatment (name)")]
        sex = str(r.get("Sex", "")).strip().lower()
        rows.append(dict(
            patient_id=pid, source_excel_row=excel_row, cohort="usa",
            sex_numeric={"male": 1, "female": 0, "m": 1, "f": 0}.get(sex, np.nan),
            first_mayo_date=start, last_mayo_followup=last,
            duration=time_zero.years((end-start).days) if pd.notna(start) and pd.notna(end) else np.nan,
            available_followup=time_zero.years((last-start).days) if pd.notna(start) and pd.notna(last) else np.nan,
            event=int(bool(event)), event_date=event[0] if event else pd.NaT,
            event_slot=event[1] if event else "", event_type=event[2] if event else "",
            prior_event=int(any(e[0] <= start for e in events)) if pd.notna(start) else np.nan,
            same_day_events=sum(e[0] == start for e in events),
            ever_bb=any(documented_therapy.BETA_BLOCKER.search(str(r.get(c, ""))) for c in tx_columns),
            qtc_baseline=q[1], qtc_date=q[0], qtc_per_10ms=qtc.per_10ms(q[1]),
            qtc_lag_days=(start-q[0]).days if pd.notna(start) and pd.notna(q[0]) else np.nan,
            qtc_delayed=delayed[1], qtc_delayed_date=delayed[0],
            delayed_entry=max(0, time_zero.years((delayed[0]-start).days))
                if pd.notna(start) and pd.notna(delayed[0]) else np.nan,
            exclusion="; ".join(reasons),
            index_events_not_counted=len(index_events),
        ))
    return pd.DataFrame(rows)
