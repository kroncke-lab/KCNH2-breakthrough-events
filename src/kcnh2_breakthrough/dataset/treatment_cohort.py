#!/usr/bin/env python3
"""Step 02: four-site treatment cohort (follow-up during beta-blocker therapy, one row per carrier).

Builds the combined cohort from the four site tables under the rules in force: record-level corrections, time zero at
the beta-blocker start, follow-up censored at a documented stop, the index-event rule, the on-treatment QTc and the
exclusion codes E1-E7. Writes the cohort twice, differing only in the QTc in the `qtc` column (on-treatment QTc or any
QTc), the flow table (every source row coded or followed), the counts of the index-event rule and the change log.

Earlier USA rule kept here: USA rows start at the first beta-blocker regimen and take the first ECG during therapy;
the analysis replaces them with the documented-treatment windows (step 05, `rules/follow_up.py`) and the first-visit
cohort (step 04). The France and Italy rows are read from the archived combined file of the first release.

Usage: python pipeline/02_treatment_cohort.py
"""
from __future__ import annotations

import contextlib
import io
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from kcnh2_breakthrough import inputs, verification
from kcnh2_breakthrough.config import NUMERIC_IDENTITY_TOLERANCE
from kcnh2_breakthrough.harmonise.combine import CohortCombiner
from kcnh2_breakthrough.paths import REPO
from kcnh2_breakthrough.rules import documented_therapy, events as event_rules, follow_up, index_event, qtc
from kcnh2_breakthrough.rules.exclusions import EXCLUSION_CODES, exclusion_code
from kcnh2_breakthrough.rules.record_corrections import matches_source, prepare_japan, tables
from kcnh2_breakthrough.rules.time_zero import years
from kcnh2_breakthrough.rules.variant_labels import (france_cdna_corrections, italy_feature_keys, kcnh2_reference,
                                                     usa_feature_keys)

LEGACY = inputs.path("legacy_combined_fr_it", verify=False)
JAPAN = inputs.path("japan_processed_march", verify=False)
USA = inputs.path("usa_processed", verify=False)
FRANCE_PROC = inputs.path("france_processed", verify=False)
ITALY_RAW = inputs.path("milan_workbook", verify=False)
FRANCE_RAW = inputs.path("bichat_events", verify=False)
ALPHA_MISSENSE = inputs.path("alphamissense", verify=False)
OUT = {"all": REPO / "data/processed/kcnh2_all_cohorts_combined_20261006_v2.2_ontx_qtc_all.csv",
       "onbb": REPO / "data/processed/kcnh2_all_cohorts_combined_20261006_v2.2_ontx_qtc_onbb.csv"}
AUDIT = REPO / "results/audit_20261006_v2.2"

# Rule columns of the cohort file (names kept from the first audit of the cohort).
RULE_COLS = ["qtc_all", "qtc_all_source", "qtc_onbb", "duration_on_tx", "event_on_tx",
             "v2_exclusion_reason", "v2_exclusion_code", "v2_flags", "v2_bb_start_date", "v2_event_date",
             "v2_event_type", "v2_end_date", "v2_bb_stop_date", "v2_tie_half_year"]
TEXT_COLS = {"qtc_all_source", "v2_exclusion_reason", "v2_exclusion_code", "v2_flags", "v2_bb_start_date",
             "v2_event_date", "v2_event_type", "v2_end_date", "v2_bb_stop_date"}
D = "duration_bblock_to_event_censoring"   # years from time zero to event or end of follow-up
E = "had_event_on_bblockers"               # first breakthrough event (1/0)
MODEL_OUTCOME = [D, E, "duration_on_tx", "event_on_tx"]


# ------------------------------------------------------------------------------------------------ USA rows
def usa_rows(usa: pd.DataFrame, date_corrections=None) -> pd.DataFrame:
    """One row per USA carrier of the processed site table under the earlier USA rule of this cohort.

    Time zero is the first regimen entry, in slot order, that names a beta-blocker; a carrier with none is excluded
    (E1). The event is the earliest of the 18 dated event entries strictly after that start; follow-up ends at the
    event or the last follow-up and is censored at the first explicit no-beta-blocker entry after the start. QTc
    columns follow `qtc.treatment_cohort_qtc`. `date_corrections` replaces the registry date table (tests).
    """
    corrections = tables().USA_DATE_CORRECTIONS if date_corrections is None else date_corrections
    out = []
    used = set()
    for _, r in usa.iterrows():
        pid = str(r["mayoid"]).strip()

        def date(col: str):
            key = (pid, col)
            if key in corrections:
                exp, fixed, _ = corrections[key]
                if not matches_source(r.get(col), exp):
                    raise ValueError(f"{key}: expected raw {exp!r}, found {r.get(col)!r}")
                used.add(key)
                return pd.Timestamp(fixed)
            return pd.to_datetime(r.get(col), errors="coerce")

        rec = {"patient_id": pid, "v2_exclusion_reason": None, "v2_flags": []}
        dob = date("date_of_birth")
        tx = []
        for s in documented_therapy.REGIMEN_SLOTS:
            name = r.get(f"{s}_treatment_name")
            if isinstance(name, str) and name.strip():
                tx.append((date(f"{s}_treatment_start_date"), name.strip()))
        bb_idx = documented_therapy.first_beta_blocker(tx)
        if bb_idx is None:
            regs = "; ".join(n for _, n in tx) or "none recorded"
            rec["v2_exclusion_reason"] = f"never on a beta-blocker (regimens: {regs})"
            out.append(rec)
            continue
        bb_start, bb_name = tx[bb_idx]
        rec.update(v2_bb_start_date=bb_start, bblocker_name=bb_name)
        if pd.isna(bb_start):
            rec["v2_exclusion_reason"] = "beta-blocker start date missing"
            out.append(rec)
            continue
        if bb_idx > 0:
            rec["v2_flags"].append(f"first regimen '{tx[0][1]}' was not a beta-blocker")

        events = []
        for k in event_rules.EVENT_SLOTS:
            col = f"{k}_event_date"
            if col not in usa.columns:
                continue
            raw = r.get(col)
            d = date(col)
            tcol = next((c for c in usa.columns if c.startswith(f"{k}_event_type")), None)
            if pd.notna(d):
                events.append((d, r.get(tcol) if tcol else None, k))
            elif isinstance(raw, str) and raw.strip():
                rec["v2_flags"].append(f"unparsed event date {col}={raw!r}")
        after = index_event.events_after_start(events, bb_start)
        lfu = date("last_date_mayo_followup")
        if after:
            ev_date, ev_type, ev_slot = after[0]
            rec.update(had_event_on_bblockers=1, v2_event_date=ev_date, v2_event_type=ev_type, v2_event_slot=ev_slot)
            end = ev_date
            if ev_slot not in event_rules.EVENT_SLOTS[:6]:
                rec["v2_flags"].append(f"breakthrough event in slot {ev_slot} (v1 read slots 1-6)")
        else:
            rec.update(had_event_on_bblockers=0)
            end = lfu
        rec["v2_end_date"] = end
        if pd.isna(end):
            rec["v2_exclusion_reason"] = "end of follow-up missing"
            out.append(rec)
            continue
        dur = years((end - bb_start).days)
        if dur <= 0:
            rec["v2_exclusion_reason"] = f"no follow-up after beta-blocker start (end {end.date()} <= start {bb_start.date()})"
            out.append(rec)
            continue
        rec[D] = dur
        if pd.notna(dob):
            rec["bblocker_age_started"] = years((bb_start - dob).days)
            rec["age_diagnosis_bblock"] = rec["bblocker_age_started"]  # time zero (historical column name)
            rec["age_event_or_followup_bblockers"] = years((end - dob).days)

        stop = documented_therapy.first_stop_after(tx, bb_idx, bb_start)
        rec["v2_bb_stop_date"] = stop
        if stop is not None and stop < end:
            rec["event_on_tx"], rec["duration_on_tx"] = 0, years((stop - bb_start).days)
        else:
            rec["event_on_tx"], rec["duration_on_tx"] = rec[E], dur

        ecgs = []
        for k in qtc.ECG_SLOTS:
            d = date(f"{k}_qtc_date")
            v = pd.to_numeric(r.get(f"{k}_qtc"), errors="coerce")
            if pd.notna(d) and pd.notna(v):
                ecgs.append((d, float(v)))
        ecgs.sort(key=lambda e: e[0])
        rec.update(qtc.treatment_cohort_qtc(ecgs, bb_start, end, rec[E] == 1, stop))
        out.append(rec)

    unused = set(corrections) - used
    if unused:
        raise ValueError(f"USA date corrections not applied (raw data changed?): {sorted(unused)}")
    df = pd.DataFrame(out)
    df["v2_flags"] = df["v2_flags"].apply(lambda x: " | ".join(x) if x else "")
    return df


# ------------------------------------------------------------------------------------------------ France sources
def _harmonized_rows(cmb: CohortCombiner, df: pd.DataFrame) -> pd.DataFrame:
    pre = df.copy()
    for optional in cmb._OPTIONAL_HARMONIZED_COLUMNS:
        if optional not in pre.columns:
            pre[optional] = pd.NA
    return pre[cmb.STANDARD_COLUMNS].copy()


def _france_workbook() -> pd.DataFrame:
    """French follow-up return, indexed by record, with `bb_documented` (a beta-blocker named in any drug column)
    and `bb_other_start` (earliest start age of a beta-blocker among the further drugs)."""
    wb = pd.read_excel(FRANCE_RAW, dtype=object)
    wb["pid"] = wb["patient_id"].astype(str).str.strip()
    names = [c for c in wb.columns if c == "bblocker_name" or (str(c).startswith("med_") and "name" in str(c))]
    wb["bb_documented"] = wb[names].apply(documented_therapy.france_names_beta_blocker, axis=1)
    wb["bb_other_start"] = wb.apply(lambda r: documented_therapy.france_other_beta_blocker_start(
        [(r[f"med_{k}_name"], r[f"med_{k}_age_started"]) for k in (2, 3, 4)]), axis=1)
    return wb.set_index("pid")


def _france_rows_from_workbook(pids, columns) -> pd.DataFrame:
    """Rows for French carriers that are only in the follow-up return, in the archived combined-file layout.
    QTc: on therapy, else the baseline value."""
    w = _france_workbook()
    rows = []
    for pid in pids:
        r = w.loc[pid]
        row = {c: (r[c] if c in w.columns else np.nan) for c in columns}
        row["patient_id"] = pid
        for c in ["age_diagnosis_bblock", "age_event_or_followup_bblockers", "had_event_on_bblockers",
                  "duration_bblock_to_event_censoring", "bblocker_age_started", "bblocker_duration",
                  "med_2_age_started", "med_3_age_started", "med_4_age_started", "qtc_min", "qtc_max",
                  "qtc_baseline", "total_events"]:
            if c in row:
                row[c] = pd.to_numeric(row[c], errors="coerce")
        q_on = pd.to_numeric(r.get("qtc_after médication"), errors="coerce")
        q_base = pd.to_numeric(r.get("qtc_baseline"), errors="coerce")
        row["qtc"] = q_on if pd.notna(q_on) else q_base
        rows.append(row)
    return pd.DataFrame(rows, columns=list(columns))


def _france_qtc_source_from_workbook(pid) -> str:
    r = _france_workbook().loc[pid]
    if pd.notna(pd.to_numeric(r.get("qtc_after médication"), errors="coerce")):
        return "on_bb"
    return "baseline" if pd.notna(pd.to_numeric(r.get("qtc_baseline"), errors="coerce")) else "missing"


# ------------------------------------------------------------------------------------------------ the cohort
def build(*, japan_source=JAPAN):
    """Combine the four site tables under the rules in force; return the cohort and the change log
    (ANALYSIS_RULES.md, Sites and analysed populations, Start of follow-up, End of follow-up and censoring, Events on
    the day therapy starts, QTc).
    """
    reg = tables()
    cmb = CohortCombiner()
    log = []
    legacy = pd.read_csv(LEGACY)
    japan_raw = pd.read_csv(japan_source)
    usa_raw = pd.read_csv(USA)

    # France: archived rows plus the eligible carriers only in the follow-up return
    fr_src = legacy[legacy.cohort.eq("france")]
    assert not set(reg.FRANCE_ADD_FROM_WORKBOOK) & set(fr_src.patient_id.astype(str))
    fr_src = pd.concat([fr_src, _france_rows_from_workbook(list(reg.FRANCE_ADD_FROM_WORKBOOK), legacy.columns)],
                       ignore_index=True)
    fr = france_cdna_corrections(_harmonized_rows(cmb, fr_src))
    it = _harmonized_rows(cmb, legacy[legacy.cohort.eq("italy")])
    jp_in, jlog = prepare_japan(japan_raw, kcnh2_reference(ALPHA_MISSENSE))
    log += jlog
    jp = cmb.harmonize_japan(jp_in)

    # France start ages: typed as text (registry), else the start of another beta-blocker, else the diagnosis age
    fpid = fr.patient_id.astype(str)
    for pid, (age, why) in reg.FRANCE_BB_START_AGE.items():
        m = fpid.eq(pid)
        assert m.sum() == 1, pid
        assert pd.isna(fr.loc[m, "bblocker_age_started"]).all(), f"{pid}: BB start no longer blank"
        fr.loc[m, "bblocker_age_started"] = age
        log.append(dict(cohort="france", patient_id=pid, change="BB start age parsed", detail=f"{why} -> {age:.3f} y"))
    wbf = _france_workbook()
    start_now = pd.to_numeric(fr["bblocker_age_started"], errors="coerce")
    need = {p for p, s0 in zip(fpid, start_now) if pd.isna(s0) and p in wbf.index and bool(wbf.at[p, "bb_documented"])}
    other = {p for p in need if pd.notna(wbf.at[p, "bb_other_start"])}
    if other != set(reg.FRANCE_BB_START_OTHER_BB) or need - other != set(reg.FRANCE_BB_START_AT_DIAGNOSIS):
        raise ValueError(f"French start-age records changed: other-BB start {sorted(other)}, diagnosis {sorted(need - other)}")
    for pid in sorted(need):
        m = fpid.eq(pid)
        if pid in other:
            new, why = reg.FRANCE_BB_START_OTHER_BB[pid]
            assert new == wbf.at[pid, "bb_other_start"], pid
            change = "BB start = start of another beta-blocker"
        else:
            new = pd.to_numeric(fr.loc[m, "age_diagnosis_bblock"], errors="coerce").iloc[0]
            assert pd.notna(new) and new == pd.to_numeric(wbf.at[pid, "age_diagnosis_bblock"]), pid
            why, change = reg.FRANCE_BB_START_AT_DIAGNOSIS[pid], "BB start = diagnosis (imputed)"
        fr.loc[m, "bblocker_age_started"] = new
        log.append(dict(cohort="france", patient_id=pid, change=change, detail=f"{why} -> {new:g} y"))
    for pid, why in reg.FRANCE_ADD_FROM_WORKBOOK.items():
        log.append(dict(cohort="france", patient_id=pid, change="added from workbook", detail=why))
    for pid, (raw, new, why) in reg.FRANCE_VARIANT_FIX.items():
        m = fpid.eq(pid)
        assert m.sum() == 1 and fr.loc[m, "variant_id"].astype(str).str.strip().eq(raw).all(), pid
        fr.loc[m, "variant_id"] = new
        log.append(dict(cohort="france", patient_id=pid, change="variant label", detail=f"{raw!r} -> {new} ({why})"))
    for raw, (new, why) in italy_feature_keys().items():
        m = it.variant_id.astype(str).eq(raw)
        for pid in it.loc[m, "patient_id"]:
            log.append(dict(cohort="italy", patient_id=pid, change="variant key", detail=f"{raw} -> {new} ({why})"))
        it.loc[m, "variant_id"] = new

    # Time zero at the beta-blocker start age (France, Italy; Japan by construction); unknown start -> excluded
    fij = pd.concat([x.assign(_src_index=x.index) for x in (fr, it, jp)], ignore_index=True)
    fi = fij.cohort.isin(["france", "italy"])
    start = pd.to_numeric(fij["bblocker_age_started"], errors="coerce")
    end = pd.to_numeric(fij["age_event_or_followup_bblockers"], errors="coerce")
    m = fi & start.notna()
    fij.loc[m, "age_diagnosis_bblock"] = start[m]
    fij.loc[m, D] = (end - start)[m]
    fij.loc[m, "time_zero_source"] = "bblocker_age_started"
    fij.loc[fij.cohort.eq("japan") & fij["time_zero_source"].isna(), "time_zero_source"] = "japan_construction"
    unknown_start = fi & start.isna()
    for col in RULE_COLS:
        fij[col] = None if col in TEXT_COLS else np.nan
    for i in fij.index[unknown_start]:
        if str(fij.at[i, "patient_id"]) in reg.FRANCE_EXCLUDE:
            continue  # untreated; excluded (and logged) below
        pid = str(fij.at[i, "patient_id"])
        if fij.at[i, "cohort"] == "france":
            if bool(wbf.at[pid, "bb_documented"]):
                raise ValueError(f"France {pid}: beta-blocker documented but no start -- start-age registry out of date")
            why = f"beta-blocker not documented (bblocker_name '{fij.at[i, 'bblocker_name']}')"
        else:
            why = "beta-blocker start age unknown"
        fij.at[i, "v2_exclusion_reason"] = why
        log.append(dict(cohort=fij.at[i, "cohort"], patient_id=fij.at[i, "patient_id"], change="excluded",
                        detail=f"{why}; event={fij.at[i, E]}"))

    us = CohortCombiner._apply_usa_variant_annotation_corrections(cmb.harmonize_usa(usa_raw))
    for col in RULE_COLS:
        us[col] = None if col in TEXT_COLS else np.nan

    # QTc on therapy (France, Italy, Japan)
    fproc = pd.read_csv(FRANCE_PROC).set_index("patient_id")
    italy = pd.read_excel(ITALY_RAW, sheet_name="Foglio1")
    italy["pid"] = italy["ID"].astype(str).str.strip().str.lower()
    italy = italy.set_index("pid")
    for i in fij.index:
        coh, pid = fij.at[i, "cohort"], str(fij.at[i, "patient_id"])
        q = pd.to_numeric(fij.at[i, "qtc"], errors="coerce")
        fij.at[i, "qtc_all"] = q
        if coh == "france":
            src = (fproc.at[pid, "qtc_source"] if pid in fproc.index else
                   _france_qtc_source_from_workbook(pid) if pid in reg.FRANCE_ADD_FROM_WORKBOOK else "missing")
            fij.at[i, "qtc_all_source"] = {"on_bb": "on_bb", "baseline": "pre_treatment"}.get(src, "none")
            fij.at[i, "qtc_onbb"] = q if src == "on_bb" else np.nan
        elif coh == "italy":
            onbb = pd.to_numeric(italy.at[pid, "QTc on BB"], errors="coerce") if pid in italy.index else np.nan
            fij.at[i, "qtc_onbb"] = onbb
            fij.at[i, "qtc_all_source"] = "on_bb" if pd.notna(onbb) else ("pre_treatment" if pd.notna(q) else "none")
        else:
            src_i = fij.at[i, "_src_index"]
            onbb = jp_in.at[src_i, "_qtc_on_treatment"]
            fij.at[i, "qtc_onbb"] = onbb
            fij.at[i, "qtc_all_source"] = "on_bb" if pd.notna(onbb) else ("pre_treatment" if pd.notna(q) else "none")
            if isinstance(jp_in.at[src_i, "_exclusion"], str):
                fij.at[i, "v2_exclusion_reason"] = jp_in.at[src_i, "_exclusion"]
    for pid, why in reg.FRANCE_EXCLUDE.items():
        m = fij.cohort.eq("france") & fij.patient_id.astype(str).eq(pid)
        assert m.sum() == 1, pid
        fij.loc[m, "v2_exclusion_reason"] = why
        log.append(dict(cohort="france", patient_id=pid, change="excluded", detail=why))

    # Index-event rule at the age-coded sites: event or last follow-up in the start year -> E7
    dur = pd.to_numeric(fij[D], errors="coerce")
    tie = index_event.start_year_tie(dur, pd.to_numeric(fij["bblocker_age_started"], errors="coerce"),
                                     fij["v2_exclusion_reason"].notna())
    for i in fij.index[tie]:
        log.append(dict(cohort=fij.at[i, "cohort"], patient_id=fij.at[i, "patient_id"],
                        change="same-year tie -> excluded (index event)",
                        detail=f"event={fij.at[i, E]}; BB start age {fij.at[i, 'bblocker_age_started']}, "
                               f"end age {fij.at[i, 'age_event_or_followup_bblockers']}"))
    fij.loc[tie, "v2_exclusion_reason"] = index_event.START_YEAR_EXCLUSION
    fij["v2_tie_half_year"] = tie.astype(int)

    # Censoring at a documented stop (Italy column, Japan registry); a French "none" entry is not a stop
    fij["duration_on_tx"] = fij[D]
    fij["event_on_tx"] = fij[E]
    tz = pd.to_numeric(fij["age_diagnosis_bblock"], errors="coerce")
    endage = pd.to_numeric(fij["age_event_or_followup_bblockers"], errors="coerce")
    stops = {}
    for pid in italy.index:
        s = pd.to_numeric(italy.at[pid, "Age at BB Stop"], errors="coerce")
        if pd.notna(s):
            stops[("italy", pid)] = (float(s), "Italy 'Age at BB Stop'")
    for i in fij.index:
        key = (fij.at[i, "cohort"], str(fij.at[i, "patient_id"]))
        stop = stops.get(key, (None, None))[0]
        if fij.at[i, "cohort"] == "japan":
            s = jp_in.at[fij.at[i, "_src_index"], "_stop_age"]
            stop = None if pd.isna(s) else float(s)
        if not follow_up.stop_ends_follow_up(stop, endage[i]):
            continue
        fij.at[i, "event_on_tx"] = 0
        fij.at[i, "duration_on_tx"] = follow_up.years_to_stop(tz[i], stop)
        fij.at[i, "v2_bb_stop_date"] = f"age {stop:g}"

    exc = fij["v2_exclusion_reason"].notna()
    fij.loc[exc, MODEL_OUTCOME] = np.nan

    # USA rows (earlier USA rule; see the module docstring)
    d = usa_rows(usa_raw).set_index("patient_id")
    upid = us.patient_id.astype(str)
    assert upid.is_unique and set(upid) == set(d.index)
    cols = [E, D, "bblocker_age_started", "age_diagnosis_bblock", "age_event_or_followup_bblockers", "bblocker_name",
            "qtc_all", "qtc_all_source", "qtc_onbb", "duration_on_tx", "event_on_tx",
            "v2_exclusion_reason", "v2_flags", "v2_bb_start_date", "v2_event_date", "v2_event_type",
            "v2_end_date", "v2_bb_stop_date"]
    us = us.set_index(upid)
    for col in cols:
        us[col] = d[col].reindex(us.index) if col in d.columns else np.nan
    exc = us["v2_exclusion_reason"].notna()
    us.loc[exc, MODEL_OUTCOME + ["bblocker_age_started", "age_diagnosis_bblock", "age_event_or_followup_bblockers"]] = np.nan
    us["time_zero_source"] = np.where(exc, pd.NA, "bb_start_date")
    us["v2_tie_half_year"] = 0
    for raw, (new, why) in usa_feature_keys().items():
        m = us.variant_id.astype(str).eq(raw)
        for pid in us.index[m]:
            log.append(dict(cohort="usa", patient_id=pid, change="variant key", detail=f"{raw} -> {new} ({why})"))
        us.loc[m, "variant_id"] = new
    for pid in us.index:
        n = us.loc[pid]
        parts = [f"excluded: {n['v2_exclusion_reason']}"] if isinstance(n["v2_exclusion_reason"], str) else []
        if isinstance(n["v2_flags"], str) and n["v2_flags"]:
            parts.append(n["v2_flags"])
        if parts:
            log.append(dict(cohort="usa", patient_id=pid, change="derived from dates", detail="; ".join(parts)))
    us = us.reset_index(drop=True)
    for key, (raw, fixed, why) in reg.USA_DATE_CORRECTIONS.items():
        log.append(dict(cohort="usa", patient_id=key[0], change=f"date corrected ({key[1]})", detail=f"{raw!r} -> {fixed}: {why}"))

    out = pd.concat([fij.drop(columns=["_src_index"]), us], ignore_index=True)
    out = out[cmb.STANDARD_COLUMNS + RULE_COLS]
    # Carriers with a clearly pathogenic variant in another LQTS gene
    for (coh, pid), why in reg.SECOND_GENE_PATHOGENIC.items():
        m = out.cohort.eq(coh) & out.patient_id.astype(str).eq(pid)
        assert m.sum() == 1, (coh, pid)
        ev = out.loc[m, E].iloc[0]
        out.loc[m, "v2_exclusion_reason"] = f"pathogenic variant in another LQTS gene: {why}"
        out.loc[m, MODEL_OUTCOME] = np.nan
        log.append(dict(cohort=coh, patient_id=pid, change="excluded", detail=f"second-gene pathogenic variant: {why} (event={ev})"))
    _label_exclusions(out)
    return out, pd.DataFrame(log)


def _label_exclusions(out: pd.DataFrame) -> None:
    """Exclusion code of every row; Japanese rows without a start age or without follow-up get E1 or E6 here.
    Labels only: no duration, event or QTc value changes."""
    codes = out["v2_exclusion_reason"].map(exclusion_code)
    dur = pd.to_numeric(out[D], errors="coerce")
    unlabeled = codes.isna() & ~dur.gt(0)
    other = out.loc[unlabeled & ~out.cohort.eq("japan"), ["cohort", "patient_id"]]
    if len(other):
        raise ValueError(f"rows without follow-up and without an exclusion reason: {other.values.tolist()[:5]}")
    start = pd.to_numeric(out["bblocker_age_started"], errors="coerce")
    end = pd.to_numeric(out["age_event_or_followup_bblockers"], errors="coerce")
    for i in out.index[unlabeled]:
        if pd.isna(start[i]):
            why, code = "never on a beta-blocker (no age at beta-blocker start)", "E1"
        elif pd.isna(end[i]):
            why, code = "no follow-up after beta-blocker start (age at last follow-up missing)", "E6"
        else:
            why, code = f"no follow-up after beta-blocker start (end age {end[i]:g} before start {start[i]:g})", "E6"
        out.at[i, "v2_exclusion_reason"] = why
        codes[i] = code
    out["v2_exclusion_code"] = codes


def flow(out: pd.DataFrame, japan_raw: pd.DataFrame) -> pd.DataFrame:
    """Every source row -> one exclusion code or followed, by site (aggregate counts only; Figure S1).

    Adds the rows that never reach the cohort: French workbook rows the archived processing did not carry (each
    stated reason checked against the workbook) and the Japanese duplicate rows dropped by `prepare_japan` (E1 when
    the duplicate has no start age, else E3).
    """
    reg = tables()
    rows = out[["cohort", "patient_id", "v2_exclusion_code", E]].copy()
    rows["patient_id"] = rows["patient_id"].astype(str)
    rows.loc[rows["v2_exclusion_code"].notna(), E] = np.nan
    extra = []
    w = _france_workbook()
    missing = set(w.index) - set(rows.loc[rows.cohort.eq("france"), "patient_id"])
    if missing != set(reg.FRANCE_NOT_CARRIED):
        raise ValueError(f"France workbook rows not carried changed: {sorted(missing ^ set(reg.FRANCE_NOT_CARRIED))}")
    for pid, (code, why) in reg.FRANCE_NOT_CARRIED.items():
        name = w.at[pid, "bblocker_name"]
        none = isinstance(name, str) and name.strip().lower() == "none"
        bbdoc = bool(w.at[pid, "bb_documented"])
        start = pd.to_numeric(w.at[pid, "bblocker_age_started"], errors="coerce")
        if pd.isna(start) and bbdoc:
            start = pd.to_numeric(w.at[pid, "age_diagnosis_bblock"], errors="coerce")
        end = pd.to_numeric(w.at[pid, "age_event_or_followup_bblockers"], errors="coerce")
        holds = {"E1": none and not bbdoc, "E2": (not bbdoc) and not none,
                 "E6": pd.notna(start) and pd.notna(end) and end < start}[code]
        if not holds:
            raise ValueError(f"France {pid}: workbook no longer shows '{why}'")
        extra.append(dict(cohort="france", patient_id=pid, v2_exclusion_code=code))
    centre = japan_raw["center_study"].astype(str).str.strip()
    sid = japan_raw["id"].astype(str).str.strip()
    for (c, i) in reg.JAPAN_DROP_DUPLICATES:
        m = centre.eq(c) & sid.eq(i)
        assert m.sum() == 1, (c, i)
        start = pd.to_numeric(japan_raw.loc[m, "age_bb_start_num"], errors="coerce").iloc[0]
        extra.append(dict(cohort="japan", patient_id=f"{i} ({c} duplicate)", v2_exclusion_code="E1" if pd.isna(start) else "E3"))
    allr = pd.concat([rows, pd.DataFrame(extra)], ignore_index=True)
    allr["code"] = allr["v2_exclusion_code"].fillna("eligible")
    t = pd.crosstab(allr["cohort"], allr["code"])
    for c in list(EXCLUSION_CODES) + ["eligible"]:
        if c not in t.columns:
            t[c] = 0
    t = t[list(EXCLUSION_CODES) + ["eligible"]]
    t.insert(0, "source_rows", t.sum(axis=1))
    t["eligible_events"] = allr[allr.code.eq("eligible")].groupby("cohort")[E].sum().astype(int)
    t = t.loc[["usa", "italy", "japan", "france"]]
    t.loc["total"] = t.sum()
    return t.reset_index().rename(columns={"index": "cohort"})


def same_day_usa_events(usa_raw: pd.DataFrame):
    """(events, carriers) at the USA site dated on the first dated beta-blocker start (not counted as outcomes)."""
    corrections = tables().USA_DATE_CORRECTIONS
    same, carriers = 0, set()
    for _, x in usa_raw.iterrows():
        pid = str(x["mayoid"]).strip()

        def dt(c):
            value = corrections[(pid, c)][1] if (pid, c) in corrections else x.get(c)
            return pd.to_datetime(value, errors="coerce")

        regimens = [(dt(f"{k}_treatment_start_date"), str(x.get(f"{k}_treatment_name") or "").strip())
                    for k in documented_therapy.REGIMEN_SLOTS if str(x.get(f"{k}_treatment_name") or "").strip()]
        bb = next((t for t, n in regimens if pd.notna(t) and documented_therapy.BETA_BLOCKER.search(n)), pd.NaT)
        for k in event_rules.EVENT_SLOTS:
            e = dt(f"{k}_event_date")
            if pd.notna(e) and pd.notna(bb) and e == bb:
                same += 1
                carriers.add(pid)
    return same, len(carriers)


def _csv_round_trip(frame: pd.DataFrame) -> pd.DataFrame:
    with tempfile.TemporaryDirectory() as td:
        frame.to_csv(Path(td) / "c.csv", index=False)
        return pd.read_csv(Path(td) / "c.csv", low_memory=False)


def main():
    """Step 02: build the treatment cohort, check it, and write the cohort files, flow table, index-event counts and
    change log (ANALYSIS_RULES.md, End of follow-up and censoring, Events on the day therapy starts).
    """
    inputs.verify(["legacy_combined_fr_it", "japan_processed_march", "usa_processed", "france_processed",
                   "milan_workbook", "bichat_events", "alphamissense"])
    with contextlib.redirect_stdout(io.StringIO()):
        out, log = build()
    reg = tables()
    for ver, col in (("all", "qtc_all"), ("onbb", "qtc_onbb")):
        o = out.copy()
        o["qtc"] = pd.to_numeric(o[col], errors="coerce")
        c = _csv_round_trip(o)
        tie = pd.to_numeric(c["v2_tie_half_year"], errors="coerce").fillna(0).astype(int).eq(1)
        # A French second-drug entry "none" at the start age is not a documented stop: on treatment throughout.
        inferred = c["cohort"].eq("france") & c["patient_id"].astype(str).isin(set(reg.FRANCE_BB_STOP_AGE))
        assert (c.loc[inferred, "duration_on_tx"] == c.loc[inferred, D]).all() and c.loc[inferred, "v2_bb_stop_date"].isna().all()
        verification.check("v2_2.inferred_stop_carriers", int(inferred.sum()))
        verification.check("v2_2.inferred_stop_durations", sorted(c.loc[inferred, D].tolist()))
        # Index-event rule: every start-year tie is excluded (E7); the USA resolves days and has none.
        assert c.loc[tie, "v2_exclusion_code"].eq("E7").all() and c.loc[tie, D].isna().all()
        assert not tie.loc[c.cohort.eq("usa")].any(), "USA resolves days; it must have no same-year ties"
        elig = c[D].notna() & c["v2_exclusion_code"].isna()   # E6 rows may carry negative durations; never analysed
        assert (c.loc[elig, "duration_on_tx"] > 0).all() and c.loc[elig, "event_on_tx"].notna().all()
        assert (c.loc[elig, "duration_on_tx"] <= c.loc[elig, D] + NUMERIC_IDENTITY_TOLERANCE).all()
        # A documented stop in the start year at an age-coded site leaves no on-treatment time: decide under the
        # index-event rule before analysing such a patient.
        stop_age = pd.to_numeric(c["v2_bb_stop_date"].astype(str).str.extract(r"^age\s*([0-9.]+)$")[0], errors="coerce")
        tz = pd.to_numeric(c["age_diagnosis_bblock"], errors="coerce")
        stop_tie = elig & c["cohort"].ne("usa") & stop_age.notna() & (stop_age - tz <= 0) & (c["duration_on_tx"] < c[D])
        assert int(stop_tie.sum()) == 0, ("documented stop in the beta-blocker start year", int(stop_tie.sum()))
        # The model reads the on-treatment outcome; the outcome ignoring stops is kept for the sensitivity analysis.
        c["duration_itt"], c["event_itt"] = c[D], c[E]
        c[D], c[E] = c["duration_on_tx"], c["event_on_tx"]
        OUT[ver].parent.mkdir(parents=True, exist_ok=True)
        c.to_csv(OUT[ver], index=False)
        n_cens = int((c.loc[elig, "duration_itt"] - c.loc[elig, D] > NUMERIC_IDENTITY_TOLERANCE).sum())
        print(f"{OUT[ver].name}: {len(c)} rows; followed {int(elig.sum())}; censored at a documented stop: {n_cens}; "
              f"events ignoring stops {int(c.loc[elig, 'event_itt'].sum())} -> on treatment {int(c.loc[elig, E].sum())}; "
              f"start-year ties excluded as index events: {int(tie.sum())}")

    AUDIT.mkdir(parents=True, exist_ok=True)
    japan_raw = pd.read_csv(JAPAN)
    with contextlib.redirect_stdout(io.StringIO()):
        table = flow(out, japan_raw)
    table.to_csv(AUDIT / "consort_v2.2.csv", index=False)
    print("\n" + table.to_string(index=False))
    log.to_csv(AUDIT / "change_log.csv", index=False)
    same, carriers = same_day_usa_events(pd.read_csv(USA))
    e7 = table.set_index("cohort").loc["total", "E7"]
    pd.DataFrame([dict(usa_same_day_events=same, usa_same_day_carriers=carriers,
                       age_cohort_start_year_excluded=int(e7))]).to_csv(AUDIT / "index_event_rule.csv", index=False)
    print(f"\nindex-event rule: USA same-day events not counted {same} (in {carriers} carriers); "
          f"age-coded sites excluded for a start-year tie {int(e7)}")


if __name__ == "__main__":
    main()
