#!/usr/bin/env python3
"""Step 07: dated USA event timelines and an audit of the event and device fields; source files are read only.

The timelines use the documented-treatment window of the rule in force (`rules/follow_up.py`) and class each event
for the severe-event sensitivity analysis (`rules/events.event_class`).

Its USA event timelines feed the severe-event sensitivity analysis. Row-level outputs stay
in results/, which is never published. No missing ICD flag is interpreted as confirmed absence.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

from kcnh2_breakthrough.paths import REPO as ROOT
from kcnh2_breakthrough.config import SEVERE_EVENT_TIME_TOLERANCE_YEARS
from kcnh2_breakthrough.dataset import documented_prescription as b
from kcnh2_breakthrough.models.qtc_imputation import japan_fields
from kcnh2_breakthrough.rules import documented_therapy, follow_up, index_event
from kcnh2_breakthrough.rules.events import EVENT_SLOTS, event_class
from kcnh2_breakthrough.rules.exposure import loss_percent
from kcnh2_breakthrough.rules.time_zero import years
from kcnh2_breakthrough import inputs
from kcnh2_breakthrough import verification
OUT = ROOT/'results/documented_treatment_v2.11/exploratory_absolute_risk'
SRC = ROOT/'results/documented_treatment_v2.11/combined_analysis.csv'


def sha(p):
    """SHA-256 of a file."""
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def build():
    """Rebuild the dated USA event timelines and the source audit used by the severe-event analysis; the source files
    are read only.
    """
    sources = [SRC,b.RAW,inputs.path('milan_workbook'),
        inputs.path('japan_return_march'),
        inputs.path('bichat_events'),
        inputs.path('bichat_full_original'),
        inputs.path('bichat_full_revised')]
    documents = list((ROOT/'manuscript/current').glob('*.docx'))
    before = {inputs.label(p):sha(p) for p in sources+documents}
    d = pd.read_csv(SRC)
    p = d[d.included_primary].copy()
    verification.check("icd.v2_11_primary", [len(p), int(p.event.sum())])
    p['prior_event_at_entry'] = p.prior_event_any
    raw = pd.read_excel(b.RAW,sheet_name='Indel and Missense KCNH2')
    raw.columns = raw.columns.str.strip()
    raw = raw.set_index('MAYOID',drop=False)
    records, slots = [], []
    for ix,r in d[d.cohort.eq('usa')].iterrows():
        s = raw.loc[r.patient_id]
        regimens = [(b.parse_date(s,f'{slot} Treatment Start Date'),s.get(f'{slot} Treatment (name)'))
                    for slot in documented_therapy.WORKBOOK_REGIMEN_SLOTS]
        courses = documented_therapy.treatment_courses(regimens)
        visit,last = b.parse_date(s,'First Date MJA Visit'),b.parse_date(s,'Last Date Mayo Followup')
        events,undated = [],[]
        for slot in EVENT_SLOTS:
            date = b.parse_date(s,f'{slot} Event Date')
            col = next(c for c in raw if c.startswith(f'{slot} Event Type'))
            label = s[col]; classification = event_class(label)
            if pd.notna(date):
                assert classification != 'unknown', (r.patient_id,slot,label)
                events.append((date,str(label).strip(),slot,classification))
            elif pd.notna(label):
                undated.append((str(label),classification))
        w = follow_up.documented_treatment_window(courses,[e[:3] for e in events],[],visit,last)
        assert w is not None
        assert w['entry'] == pd.Timestamp(r.entry)
        assert np.isclose(w['duration'],r.duration) and w['event'] == r.event
        entry = w['entry']; end = min(w['course_stop'],last)
        starts = {s.normalize() for s,_ in courses}
        before_events = [e for e in events if e[0] <= entry]
        prior_arrhythmia = any(e[3] in ('strict','ambiguous_ventricular') for e in before_events)
        prior_icd = any('icd' in str(name).lower() and (pd.isna(date) or date<=entry)
                        for date,name in regimens)
        undated_serious = any(c in ('strict','ambiguous_ventricular') for _,c in undated)
        if ix in p.index:
            p.loc[ix,'prior_event_at_entry'] = int(bool(before_events))
        rec = r.to_dict()
        rec.update(wt_percent=100-loss_percent(r.peak_tail_raw),prior_arrhythmia=prior_arrhythmia,
                   documented_baseline_icd=prior_icd,undated_serious=undated_serious,
                   no_recorded_prior=not(prior_arrhythmia or prior_icd or undated_serious),
                   followup_end=end.isoformat(),full_treated_duration=years((end-entry).days))
        for endpoint in ('strict','broad'):
            severe = [e for e in events if e[3]=='strict' or (endpoint=='broad' and e[3]=='ambiguous_ventricular')]
            matches = index_event.countable_events(severe, entry, end, [a for a, _ in courses])
            rec[f'{endpoint}_event'] = int(bool(matches))
            rec[f'{endpoint}_duration'] = years(((matches[0][0] if matches else end)-entry).days)
            rec[f'{endpoint}_label'] = matches[0][1] if matches else ''
        records.append(rec)
        for date,label,slot,classification in events:
            slots.append(dict(key=r.key,slot=slot,date=date.isoformat(),label=label,classification=classification,
                              before_or_at_entry=date<=entry,in_treated_followup=entry<date<=end,
                              start_day=date.normalize() in starts))
    m = pd.DataFrame(records)
    verification.check("icd.mayo_rows", [len(m), int(m.included_primary.sum())])
    m.to_csv(OUT/'icd_mayo_patients.csv',index=False)
    pd.DataFrame(slots).to_csv(OUT/'icd_mayo_event_audit.csv',index=False)
    p.to_csv(OUT/'icd_prediction_inputs.csv',index=False)

    it = pd.read_excel(sources[2],sheet_name='Foglio1')
    it['patient_id'] = it.ID.astype(str).str.strip().str.lower()
    it = p[p.cohort.eq('italy')].merge(it,on='patient_id',validate='one_to_one')
    jp = pd.read_excel(sources[3],sheet_name='KCNH2_Collaboration_Data')
    fields = japan_fields(); fields['icd_raw'] = jp.loc[fields.index,'ICD_Placed']
    fields['shock_age'] = pd.to_numeric(jp.loc[fields.index,'Age_at_Appropriate_ICD_Shock'],errors='coerce')
    jp = p[p.cohort.eq('japan')].merge(fields[['patient_id','icd_raw','shock_age']],on='patient_id',validate='one_to_one')
    # Original French ICD fields supply device history but do not date serious events.
    fr = pd.read_excel(sources[5],header=1)
    fr['patient_id'] = fr.ID.astype(str).str.strip().str.lower()
    fr = fr[fr.patient_id.isin(p.loc[p.cohort.eq('france'),'patient_id'])]
    assert fr.patient_id.is_unique
    verification.check("icd.france_rows", len(fr))
    original_icd = fr.Placed.astype(str).str.strip().str.lower()
    audit = dict(
        mayo=dict(primary_n=181,primary_composite_events=11,
                  dated_event_slots=int(sum(pd.DataFrame(slots).key.isin(p.key))),
                  strict_events=int(m.loc[m.included_primary,'strict_event'].sum()),
                  broad_events=int(m.loc[m.included_primary,'broad_event'].sum()),
                  no_recorded_prior_n=int((m.included_primary&m.no_recorded_prior).sum()),
                  later_first_strict_after_nonsevere=int(((m.strict_duration>m.duration+SEVERE_EVENT_TIME_TOLERANCE_YEARS)&m.strict_event.eq(1)&m.included_primary).sum()),
                  missing_dedicated_icd_status=181),
        italy=dict(primary_n=155,first_composite_events=13,
                   first_on_bb_event_types=it.loc[it.event.eq(1),'Type of CE on BB'].str.strip().value_counts().to_dict(),
                   icd_yes=int(it.ICD.eq(1).sum()),icd_age_known=int(it['Age at ICD'].notna().sum()),
                   icd_at_or_before_start=int((it['Age at ICD']<=it['Age at BB']).sum()),
                   limitation='Only first on-treatment event type/date; later serious outcomes after syncope unavailable.'),
        japan=dict(primary_n=38,first_composite_events=9,icd_flag_known=int(jp.icd_raw.notna().sum()),
                   dated_appropriate_shock=int(jp.shock_age.notna().sum()),
                   limitation='No consistent first-event type, previous arrest history, or ICD implantation date.'),
        france=dict(primary_n=52,first_composite_events=16,
                    original_icd_flags=original_icd.value_counts().to_dict(),
                    limitation='Original source has lifetime event/device labels, not dated serious-event timeline.'),
        endpoint_notes=['Strict = SCA/ACA/SCD or explicitly VF-labeled event; generic shock and TdP added only in broad sensitivity.',
            'No recorded prior is an exploratory restriction, not a verified device-free primary-prevention cohort.',
            'No missing event/device information is coded as a negative.',
            'Actual treatment includes adjunctive procedures/devices; these risks are not beta-blocker-only counterfactual risks.'])
    after = {inputs.label(p):sha(p) for p in sources+documents}
    assert all(before[inputs.label(s)]==after[inputs.label(s)] for s in sources)
    result = dict(audit=audit,source_hashes={inputs.label(s):before[inputs.label(s)] for s in sources},
                  documents_before={inputs.label(s):before[inputs.label(s)] for s in documents},
                  documents_after={inputs.label(s):after[inputs.label(s)] for s in documents},
                  private_configuration_sha256=inputs.private_configuration(),
                  manuscript_written=False)
    (OUT/'icd_source_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(audit,indent=2))

def main():
    """Step 07: write the USA event timelines and the source audit."""
    build()


if __name__ == "__main__":
    main()
