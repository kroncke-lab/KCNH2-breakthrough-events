## v2.10 supporting-analysis protocol (19 Oct 2026; fixed before new fits)

Authorization: documented beta-blocker follow-up and age adjustment; leave pore adjustment for reviewers.
The v2.9 primary cohort, outcomes and estimates remain frozen. These are secondary checks, not a new
primary analysis.

- Use the v2.9 genetically eligible observation cohort. Reconstruct Mayo prescription courses from all five
  dated regimen slots, ordered by date. A named beta-blocker starts/continues a course; an explicit untreated
  or no-beta-blocker regimen (existing `NO_BB_REGIMEN`) stops it. Device-only entries do not establish a stop.
  Undated or ambiguous changes are audited, not silently converted to treatment dates. Prescription records
  do not establish adherence, dose adequacy or uninterrupted drug use.
- Main treatment check: first documented course overlapping specialist follow-up. Entry is the later of
  course start and first Mayo visit; exit is first subsequent qualifying event, explicit stop or last follow-up.
  Start/restart-day events are indications, not outcomes. Events on a stop date count, consistent with v2.9;
  intraday order is unavailable. Events before joint entry remain history. Time zero is joint entry.
  Elsewhere retain v2.9 documented beta-blocker windows, excluding French starts imputed from diagnosis.
- Mayo QTc is the latest dated ECG on/before the new entry; no post-entry ECG is substituted. Report its
  on-treatment status (ECG strictly after course start) and lookback. Non-Mayo on-treatment QTc remains
  undated. Retain sex and assay values; do not impute dates, outcomes or missing baseline QTc.
- Fit sex + QTc + current, pooled and site-stratified. Add age at entry as a linear term per 10 years both
  to the original primary and the treatment-restricted model. Report all exclusions due to missing age.
- Fixed supporting checks: Mayo-only; follow-up after treatment entry ignoring subsequent recorded stops
  (same patients/covariates); Mayo QTc known on treatment within 365 days; all Mayo treated intervals with
  gaps excluded and follow-up ending at the first qualifying event whether on or off treatment; treatment-start
  time scale with delayed entry (site-stratified); attained-age time scale (site-stratified) for original and
  treatment cohorts. Other sites lack complete restart histories; the all-intervals check only changes Mayo.
- Cox partial likelihood uses Efron ties. Report model-based and variant-cluster confidence intervals,
  incremental current likelihood-ratio tests and apparent discrimination. For original age-adjusted and
  treatment pooled models, quantify optimism and gain uncertainty with 1,000 variant-cluster bootstrap draws
  (seed 20261019; failed draws reported). These are internal checks, not external validation.
- Audit source event types and pretreatment QTc availability. Do not infer an undated symptom history as a
  baseline covariate or manufacture a pooled hard-event endpoint. Drug/dose and pore models are deferred.

Reproduce: `python pipeline/05_documented_prescription.py` (requires pandas, openpyxl, numpy and R survival).
Outputs: `results/specialist_care_v2.10/`; source/protocol hashes and local patient-level provenance are retained
there. Only selected supporting rows enter the existing figures/tables document; figures remain unchanged.

Table 1 reports only the primary analysis patients. Its footnote identifies the complete-case subset;
Table S1 and Figure S1 retain the missingness and cohort-flow detail.
