# Analysis rules

This document states the rules of the analysis in force at release 2.13. Each section gives the rule, the reason
for it where one was recorded, and the display item that shows its effect. Display items are numbered as in the
article: Tables 1 and 2 and Figures 1 to 3 in the main text, Figures S1 to S5 and Tables S1 to S3 in the
supplement. How each rule came about is in `CHANGELOG.md`; files and columns are described in `docs/DATA_DICTIONARY.md`.

Unless stated otherwise, a hazard ratio (HR) is per 10 percentage points of peak tail current loss, from a Cox
model adjusted for sex and QTc, with its 95% confidence interval (CI). Counts are written as events/patients.
All results quoted are those of release 2.13.

Each rule is implemented once, in the module of `src/kcnh2_breakthrough/rules/` named in its section ("Code"); the
module docstring states the same rule. The dataset builders in `src/kcnh2_breakthrough/dataset/` apply the rules in
pipeline order. Two intermediate cohorts that later steps read still follow an earlier USA definition, and say so in
their docstrings: the treatment cohort (step 02; USA rows from the first beta-blocker regimen) and the first-visit
cohort (step 04; USA follow-up from the first visit, any treatment). The documented-treatment windows of step 05
replace their USA rows in every reported analysis.

## Sites and analysed populations

**Rule.** Four sites contributed: Bichat Hospital, Paris (France); Istituto Auxologico Italiano, Milan (Italy); the
National Cerebral and Cardiovascular Center, Suita, and Shiga University of Medical Science, Otsu (Japan); and Mayo
Clinic, Rochester, Minnesota (USA). Three nested populations are used. The site registry is every unique KCNH2
carrier in the site data whose variant is in scope (1,043 carriers: France 287, Italy 158, Japan 345, USA 253).
Patients followed during treatment are registry carriers with positive follow-up time during documented
beta-blocker therapy (66/542). The primary analysis cohort is the subset with sex, QTc and peak tail current
available (51/440, 172 distinct variants). Duplicate source records and records without a KCNH2 variant are removed
before any count and never appear in a table.

**Reason.** Counting from each site's full registry shows how the analysed patients were selected from the
carriers each site holds.

**Selection at the French site.** The French registry was supplied in full, but follow-up records were returned for
a subset that preferentially included patients with symptoms. French and pooled event proportions therefore
describe the study sample, not population risk.

**Shown in.** Figure S1; Table 1; Table S1.

**Code.** `rules/sites.py`, `rules/exclusions.py`; flow in `dataset/treatment_cohort.py` and `dataset/registry.py`.

## Eligible variants

**Rule.** A carrier is in scope only if the KCNH2 variant is a missense substitution: one amino acid replaced by
a different one, with the reference residue matching the canonical KCNH2 protein (UniProt Q12809). In-frame
insertions, deletions and duplications are out of scope even when their peak tail current was measured.
Substitutions of the initiator methionine (start-loss) are not treated as missense. Frameshift, nonsense,
synonymous, splice-only and unresolved labels are out of scope. The same rule applies at all four sites.

**Reason.** The study population was defined as carriers of missense variants. Start-loss variants were judged
categorically different from missense substitutions.

**Shown in.** Figure S1 (registry counts by site).

**Code.** `rules/genetic_scope.py`; inventory in `dataset/registry.py`.

## Additional variants and unresolved variant identity

**Rule.** A carrier is excluded when an additional variant is documented as explanatory: a clearly pathogenic
variant in another long QT syndrome gene, or an additional pathogenic KCNH2 variant. Variants of uncertain
significance in other genes do not exclude a carrier, and a blank second-variant field is not read as a negative
test. Records whose reported KCNH2 protein change matches the KCNQ1 reference residue and not the KCNH2 residue are
excluded, because the gene cannot be confirmed. A record whose reported protein change and cDNA describe different
substitutions is excluded until the site resolves it; no allele is inferred. A reported label is corrected only
when the reported cDNA or a site response supports the correction. Every correction and exclusion of this kind is
held in a private registry and summarised by category in the run output.

**Reason.** A second disease-causing variant would confound the association between KCNH2 channel function and
events. A record that cannot be assigned to one variant has no valid peak tail current value.

**Shown in.** Figure S1 (registry counts by site).

**Code.** `rules/additional_variants.py`, `rules/site_response.py`, `rules/record_corrections.py`.

## Documented beta-blocker therapy

**Rule.** Follow-up counts only during documented beta-blocker therapy. At the USA site, treatment courses are
rebuilt from up to five dated regimen entries in date order: a named beta-blocker starts or continues a course, an
explicit untreated or no-beta-blocker entry ends it, and device-only entries do not end it. A patient with an undated
beta-blocker or no-beta-blocker entry is not followed, because the course cannot be rebuilt. At France, Italy and
Japan, therapy is documented by a recorded age at the start of beta-blocker therapy. A French start age taken from a
second recorded beta-blocker is accepted; a start imputed from the age at diagnosis is not. The agent at the start of
therapy is recorded. Dose and adherence are not available and are not inferred.

**Reason.** The question concerns events that occur during beta-blocker therapy. A prescription record establishes
therapy but not adherence or adequate dose.

**Shown in.** Figure S1; Figure S4 (rows "Follow-up continued past treatment stop" and "Mayo Clinic follow-up from
first visit, any treatment").

**Code.** `rules/documented_therapy.py`; USA window in `rules/follow_up.py`.

## Start of follow-up

**Rule.** At the USA site, follow-up starts at the later of two dates: the start of the first documented
beta-blocker course that overlaps Mayo Clinic specialist follow-up, and the first Mayo Clinic specialist visit. For
patients treated before their first visit (122 of the 181 USA patients in the primary cohort), follow-up therefore
starts at that visit. At France, Italy and Japan, follow-up starts at the recorded age at the start of beta-blocker
therapy. Time is in years: elapsed days divided by 365.25 at the USA site, the difference between recorded ages
elsewhere.

**Reason.** At Mayo Clinic, events before the first specialist visit were not observed under specialist care; the
same entry point was used by Rohatgi et al. (J Am Coll Cardiol 2017). France, Italy and Japan record no
first-visit, referral or enrolment date, so the start of therapy is taken as the start of care at the site. This is
an assumption that the sites may correct. The observation windows therefore differ between sites.

**Shown in.** Table 1 (footnote); Figure 1 (legend); Figure S4 (rows "Beta-blocker start clock with delayed entry"
and "Attained age").

**Code.** `rules/time_zero.py`.

## End of follow-up and censoring

**Rule.** Follow-up ends at the first breakthrough event, at a documented stop of beta-blocker therapy, or at the
last follow-up, whichever comes first. At the USA site an event dated on the day a course stops is counted. At the
other sites a recorded stop age ends follow-up; a later drug entry that reads "none" is not a documented stop. A last
follow-up on or before the start of follow-up gives no follow-up time and the patient is not followed (E6). A
documented stop on or before the start would leave no on-treatment time; the build stops for a decision (none occurs).
Follow-up longer than 75 years is treated as a data error.

**Reason.** The sites do not record events after a documented stop of therapy.

**Shown in.** Figure S4 (row "Follow-up continued past treatment stop").

**Code.** `rules/follow_up.py`.

## Breakthrough event

**Rule.** The outcome is the first site-reported cardiac event during beta-blocker therapy: syncope, seizure,
aborted cardiac arrest, ventricular arrhythmia including torsades de pointes, implantable cardioverter-defibrillator
(ICD) shock, or sudden death. At the USA site it is the earliest of up to 18 dated event entries after the start of
follow-up, of any recorded type. In Italy it is the first cardiac event recorded on therapy. In Japan it is the
earlier of the age at the first event after the start of therapy and the age at the first appropriate ICD shock. In
France it is the event on therapy recorded in the returned record. Seizures recorded by the sites count as events.
Events were reported by the sites and not adjudicated centrally. Event types are recorded only at the USA and
Italian sites.

**Reason.** Counting seizures follows Rohatgi et al. (2017), whose breakthrough events were syncope or seizures,
aborted cardiac arrest, appropriate ICD shocks and sudden death. Ventricular arrhythmias and ICD shocks are counted
as the sites reported them, because the appropriateness of a shock could not be checked independently.

**Shown in.** Tables 1 and 2; Figures 1 to 3.

**Code.** `rules/events.py`; Japanese event ages in `ingest/japan.py`.

## Events on the day therapy starts

**Rule.** An event on the day beta-blocker therapy starts is the indication for treatment, not an outcome. At the
USA site, where events and treatments are dated, such an event is not counted, including an event on the start date
of a later course, and the patient is followed forward. At France, Italy and Japan, where events are recorded as
ages in whole years, a patient whose event, documented stop or last follow-up falls in the year therapy started has
no observable time on therapy and is excluded (E7). The first-visit cohort behind the sensitivity row "Mayo Clinic
follow-up from first visit, any treatment" applies the USA rule to the first beta-blocker start date only.

**Reason.** Counting the presenting event would treat the reason for starting therapy as a failure of therapy. With
whole-year ages the same day cannot be told from the same year. Removing only the events would select on the
outcome, so the whole tied group is excluded.

**Shown in.** Figure S1; Figure 1 (legend).

**Code.** `rules/index_event.py`; exclusion codes in `rules/exclusions.py`.

## QTc

**Rule.** At France, Italy and Japan the QTc is the value recorded during beta-blocker therapy; measurement dates are
not available. At the USA site the QTc is from the latest dated ECG on or before the start of follow-up, and an ECG
counts only when both its date and its QTc are recorded. Of the 181 USA patients in the primary cohort, 118 have this
ECG after the start of therapy and 63 on or before it (48 on the start day). No ECG after the start of follow-up is
used. Text entries are treated as missing, except one entry whose text was adjudicated and recorded in the private
registry. Values above 1,000 ms are treated as missing (at the USA site such an ECG is skipped, so the latest earlier
ECG is used); the remaining values are limited to the range 300 to 600 ms
and entered per 10 ms. At release 2.13 one value lay above 600 ms and was set to 600 ms.

**Reason.** The analysis concerns patients on therapy, so the QTc recorded on therapy is used where it exists. At
the USA site the QTc is fixed at entry so that the covariate never depends on information after the start of
follow-up.

**Shown in.** Table 1 (footnote); Figure S4 (rows "USA: QTc during therapy, 1 year or less before entry" and
"Missing QTc imputed").

**Code.** `rules/qtc.py`.

## Peak tail current loss

**Rule.** Peak tail current was measured for each variant by automated patch clamp in cells co-expressing variant
and wild-type channels, and expressed as a percentage of wild-type current. Values are limited to 0-100% of wild
type, so a variant with current above wild type is assigned no loss. Loss runs from 0% (wild-type current) to 100%
(no current) and enters the models per 10 percentage points. In the code the same quantity is a dysfunction score
from 0 to 4, divided by 0.4.

**Reason.** Peak tail current was selected as the most direct available measure of variant-level loss of
repolarising current. Co-expression with wild type mimics the heterozygous genotype of the patients.

**Shown in.** Table 2; Figures 1 to 3; Figures S2 to S5.

**Code.** `rules/exposure.py`; the 0-4 score is built in `ingest/variant_features.py`.

## Trafficking loss

**Rule.** Cell-surface trafficking was measured for each variant in a separate assay with expression of the
variant alone. Scores are limited to 0-100% of wild type, scores whose standard error is missing or
20 or more are discarded, and loss is scaled as for peak tail current. Trafficking enters only the assay comparison.

**Reason.** The comparison asks whether each assay adds information beyond the other.

**Shown in.** Figure S3.

**Code.** `rules/exposure.py`.

## Assigning variant measurements to patients

**Rule.** Protein changes are written in one-letter notation (for example p.Ala561Val becomes A561V) and matched
exactly to the variant-level table. At the USA site the variant is the protein change paired with the KCNH2 gene
entry, not the first gene listed. A variant measured in more than one peak tail current data set takes its value from
the first data set in a fixed order (`docs/DATA_DICTIONARY.md`). Missing assay values are never imputed.
Documented relabels: French protein typos are read from the reported cDNA; USA labels at impossible KCNH2
positions are read at the position the variant table holds; spellings of one variant, including typing slips in an
amino-acid name, are read as that variant; an assay value stored in the variant table under the wrong key moves to the
right key. These label maps (French typos, USA positions, USA and Italian variant-table keys, spellings and assay
keys) are held in the private registry and reported only as counts by category. A
Japanese record with a blank protein field takes its protein change from the free-text variant field when the
reference residue matches KCNH2 (the first such missense change when several are written).

**Shown in.** Table 1 (distinct variants); Figure S1.

**Code.** `rules/variant_labels.py`.

## Missing data and QTc imputation

**Rule.** The primary analysis uses complete cases. Of the 542 patients followed during treatment, 102 lack the QTc
required for the primary model (81 of them in Japan); none lacks sex or peak tail current. In a sensitivity analysis
the missing QTc values are imputed 100 times by normal linear regression with draws of the coefficients and the
residual variance from their posterior distribution. One model serves France, Italy and Japan, where the target is
the QTc on therapy; a second serves the USA site, where the target is the QTc at entry. Predictors are site (first
model only), sex, age at the start of follow-up, beta-blocker type (first model only: non-selective, other or
unnamed), peak tail current loss, event status and the Nelson-Aalen cumulative hazard. Where recorded, the
pre-treatment QTc is added with a site-specific slope in the first model; in the USA model the first later ECG during
follow-up is added with an indicator of a beta-blocker started between the two ECGs. Of the 102 values, 83 are
imputed with a pre-treatment QTc (78 in Japan), 13 with a later USA ECG and 6 from the other predictors alone.
Imputed values are limited to 300 to 600 ms. Cox estimates are combined across imputations by Rubin's rules. Sex,
peak tail current, follow-up and events are never imputed.

**Reason.** Missing QTc is concentrated in Japan, so the complete-case cohort under-represents Japanese patients.
Event status and the cumulative hazard are included so that the imputation model is compatible with the Cox model
(White and Royston, Stat Med 2009).

**Shown in.** Table S1; Figure S1; Figure S4 (rows "Missing QTc imputed" and "Missing QTc imputed, site-specific
baselines").

## Primary model

**Rule.** A Cox proportional hazards model of time to the first breakthrough event, with male sex, QTc per 10 ms
and peak tail current loss per 10 percentage points, fitted to the pooled primary cohort without site terms. Ties
are handled by the Efron method; CIs and P values are Wald unless stated. Result: 51/440, 172 variants; HR 1.45
(1.17-1.80), P < 0.001. An independent fit with the R survival package gives the same estimate. Adding peak tail
current to sex and QTc improves fit (likelihood-ratio P < 0.001).

**Reason.** Sex and QTc are established clinical predictors; peak tail current is the variant-level exposure under
study.

**Shown in.** Table 2; Figure 3 (all sites); Figure S4 (first row).

**Code.** `models/documented_treatment.py` (fits); `models/figure_values.py` (release 2.13 estimates);
`models/specifications.py` (every displayed model), refitted in R by `r/verify_models.R`.

## Proportional hazards

**Rule.** Proportional hazards are assessed with scaled Schoenfeld residuals. In the primary model the test gives
P = 0.015 for sex, P = 0.71 for QTc and P = 0.15 for peak tail current. Because sex departs from proportional
hazards, a model with sex-specific baseline hazards is reported as a sensitivity analysis.

**Shown in.** Figure S4 (row "Sex-specific baseline hazard"). The P values are quoted in the article text and released
as `text_values` in the aggregate release.

**Code.** `models/documented_treatment.py`; `r/figure_values.R` (cox.zph); `models/display_values.py` (release).

## Discrimination and the resampling unit

**Rule.** Discrimination is Harrell's C-index of the model with sex and QTc, without and with peak tail current
loss. The uncertainty of the gain comes from 1,000 bootstrap resamples of variants: variants are drawn with
replacement and all carriers of a drawn variant enter together. Optimism is estimated by refitting both models in
each resample and comparing performance in the resample with performance in the original data; the mean optimism
is subtracted. Resamples with non-finite estimates or a standard error above 10 are discarded and counted. Result:
apparent C-index 0.715 without and 0.771 with peak tail current; gain 0.057 (0.019 to 0.116); optimism-corrected
C-indices 0.709 and 0.762 (gain 0.053).

**Reason.** Peak tail current is measured once per variant. Patients who share a variant share its value, so
resampling patients one at a time would overstate the information in the data.

**Shown in.** Table 2.

**Code.** `models/documented_treatment_resampling.py` and `models/figure_values.py` (variant-cluster bootstrap);
`r/figure_values.R` (R bootstrap).

## Held-out sites

**Rule.** Each site is held out in turn. The models are fitted to the other three sites and the C-index is computed
in the held-out site. The all-sites value pools patient pairs within the same site. Its CI comes from 1,000
resamples of variants within each held-out site with the fitted models kept fixed; a second interval refits the
models in each of 1,000 variant resamples of the whole cohort. Result: 0.698 to 0.755; gain 0.057 (0.003 to 0.118);
with refitting, -0.002 to 0.141.

**Reason.** This is an internal-external check of whether the gain carries over to a site that was not used for
fitting. It is not an external validation, because variants are shared between sites.

**Shown in.** Table S3.

**Code.** `models/heldout_sites.py`; `models/figure_values.py`.

## Assay comparison

**Rule.** In the primary-cohort patients with both assays measured (46/395), peak tail current loss and trafficking
loss are each added to sex and QTc, and then fitted together. Nested likelihood-ratio tests ask whether each assay
adds information beyond the other. The gains in C-index are compared over 1,000 paired variant resamples, with a
two-sided P value from the bootstrap distribution of the difference. Result: in the joint model, HR 1.49 (1.16-1.91)
for peak tail current and 1.00 (0.88-1.14) for trafficking; peak tail current beyond trafficking P < 0.001,
trafficking beyond peak tail current P = 0.94; difference in C-index gain 0.053 (0.002 to 0.121), P = 0.04.

**Reason.** Both assays are compared in the same patients, so that differences between the samples cannot explain
a difference between the assays.

**Shown in.** Figure S3.

**Code.** `models/documented_treatment_resampling.py` (common-assay bootstrap); `models/figure_values.py`.

## Heterogeneity across sites

**Rule.** Site-specific HRs come from separate models adjusted for sex and QTc. The interaction between peak tail
current loss and site is tested by a likelihood-ratio test with 3 degrees of freedom, comparing models with and
without site-by-current terms; both models include site as a covariate. Result: chi-square 6.93, P = 0.074. As a
sensitivity analysis, the same test with site-specific baseline hazards gives chi-square 7.86, P = 0.049.
Cluster-robust (sandwich) P values are not used for interactions. The pooled HR is presented as an average over sites
whose estimates differ. Japan differs from the other three sites: its estimate is the lowest, 1.13 (0.66-1.94; 11/51),
against France 1.22 (0.86-1.73; 16/53), Italy 1.58 (0.95-2.63; 13/155) and USA 2.39 (1.15-4.98; 11/181). The sites
also differ in patient selection, observation window and QTc recording.

**Reason.** Each site contributes 11 to 16 events to the interaction terms. With so few events, cluster-robust Wald
tests of the interaction are unreliable, so likelihood-ratio tests are used.

**Shown in.** Figure 3; Figure S4 (rows "Site omitted or combined").

**Code.** `models/figure_values.py`; interaction models in `models/specifications.py`.

## Sensitivity analyses

Each analysis repeats the primary analysis with one change. All use the primary cohort (51/440) unless another count
is given.

| Analysis | What changes | Why | Events/patients | HR (95% CI) |
| --- | --- | --- | --- | --- |
| Variant-cluster robust CI | Standard errors allow correlation among patients who share a variant | Carriers of one variant share its measured value | 51/440 | 1.45 (1.21-1.75) |
| Age at entry | Age at the start of follow-up added, per 10 years | Checks whether age at entry explains the association | 51/440 | 1.44 (1.16-1.79) |
| Site-specific baseline hazard | Model stratified by site | Sites differ in selection and observation window | 51/440 | 1.40 (1.13-1.74) |
| Sex-specific baseline hazard | Model stratified by sex; sex is then not a covariate | Sex departs from proportional hazards | 51/440 | 1.48 (1.18-1.85) |
| Attained age | Age is the time scale, entry at the age at the start of follow-up; site-specific baseline hazards | Time zero differs between sites | 51/440 | 1.44 (1.14-1.81) |
| Pore region | Indicator of a variant in the pore region (residues 550 to 650) added | Pore-region location is an established risk marker in LQT2 (Moss et al., Circulation 2002) | 51/440 | 1.46 (1.16-1.84) |
| Missing QTc imputed | 102 patients without QTc added, QTc imputed 100 times | Missing QTc is concentrated in Japan | 66/542 | 1.27 (1.08-1.49) |
| Missing QTc imputed, site-specific baselines | As above, stratified by site | As above | 66/542 | 1.24 (1.06-1.46) |
| USA: QTc during therapy, 1 year or less before entry | USA patients kept only when the entry ECG was recorded during therapy and within 365 days before entry | The USA entry ECG may precede therapy | 50/373 | 1.38 (1.12-1.70) |
| Beta-blocker start clock with delayed entry | Time measured from the start of therapy; each patient enters the risk set at the start of follow-up; site-specific baseline hazards | USA patients treated before their first visit enter after the start of therapy | 51/440 | 1.40 (1.13-1.73) |
| Follow-up continued past treatment stop | No censoring at a documented stop | Checks the effect of censoring at a stop | 51/440 | 1.47 (1.18-1.82) |
| Mayo Clinic follow-up from first visit, any treatment | Earlier definition: USA follow-up from the first visit to the last follow-up whether or not therapy was documented; two French patients with an inferred start included | Compares with the definition used before documented therapy was required | 51/468 | 1.45 (1.17-1.81) |
| Prior events, without adjustment | USA and Italy only; site-specific baseline hazards | Only these sites recorded events before therapy | 24/336 | 1.83 (1.19-2.82) |
| Prior events, with adjustment | As above, plus a cardiac event before therapy (USA: before or on the day the documented course started; Italy: first event before the start of therapy, or in the start year if it is not the event on therapy) | Checks whether events before therapy explain the association | 24/336 | 1.83 (1.18-2.83) |
| France omitted | Three sites | Checks that no single site drives the pooled estimate | 35/387 | 1.49 (1.13-1.97) |
| Italy omitted | Three sites | As above | 38/285 | 1.39 (1.09-1.77) |
| Japan omitted | Three sites | As above | 40/389 | 1.60 (1.22-2.10) |
| USA omitted | Three sites | As above | 40/259 | 1.35 (1.08-1.69) |
| France and Italy combined | The two European sites only | Estimate for the European sites together | 29/208 | 1.45 (1.09-1.91) |
| Adjusted for ClinVar P/LP | Indicator of a pathogenic or likely pathogenic ClinVar classification added | Checks whether current loss stands in for ClinVar classification | 51/440 | 1.46 (1.17-1.82) |
| P/LP variants only | Patients whose variant is classified P/LP | As above | 26/173 | 1.42 (1.00-2.02) |
| All other classifications | Patients whose variant is not classified P/LP | As above | 25/267 | 1.47 (1.09-1.96) |

**Shown in.** Figure S4.

**Code.** `models/figure_values.py`; `models/pore_sensitivity.py`, `models/severe_events.py`,
`models/qtc_imputation.py`.

## Kaplan-Meier displays

**Rule.** Patients are divided into thirds of peak tail current loss within each displayed cohort, with cut points
at the tertiles of loss weighted by patient; patients sharing a value fall in the same third. The
cumulative probability of a first event is 1 minus the Kaplan-Meier estimate, shown to 15 years with pointwise 95%
CIs from the log-log Greenwood formula. The log-rank test covers 15 years. Numbers at risk count patients with at
least that many years of follow-up. Cut points are 55.92% and 88.64% loss in the primary cohort and 65.75% and 89.44%
in all patients followed during treatment. They describe the data and are not treatment thresholds.

**Shown in.** Figure 1; Figure S2; Figure S5 (exploratory: patients with QTc of 500 ms or less, thirds cut at the
Figure 1 cut points).

**Code.** `models/documented_treatment.py` (Kaplan-Meier stage); `models/display_values.py` (public curve grid).

## Multivariable comparison model

**Rule.** In the primary cohort, a Cox model with age at the start of follow-up (per 10 years), male sex, QTc (per
10 ms), a variant in the pore region (residues 550 to 650) and a ClinVar P/LP classification is fitted without and
with peak tail current loss. Result: peak tail current HR 1.45 (1.15-1.83) in the full model; apparent C-index 0.744
without and 0.773 with peak tail current; likelihood-ratio chi-square 15.4 with 1 degree of freedom, P < 0.001. This
model has more terms than the primary model, so its C-index gain is not the primary estimate.

**Shown in.** Figure 2.

**Code.** `models/specifications.py` (`multivariable_without`, `multivariable_with`); `models/display_values.py`.

## ClinVar classification

**Rule.** ClinVar classifications come from a snapshot of KCNH2 records retrieved in October 2026 and frozen for the
analysis. A variant is matched by its exact cDNA change on NM_000238 when the cDNA is recorded and agrees with the
protein change, and otherwise by protein change. Pathogenic and likely pathogenic are coded 1; benign, likely
benign, uncertain significance, conflicting, not provided and no matching record are coded 0. The coding serves the
analysis only and does not reclassify any variant. No variant in the primary cohort was classified benign or likely
benign. ClinVar enters only sensitivity analyses and the comparison model.

**Reason.** These analyses check whether peak tail current carries information beyond ClinVar classification.
ClinVar classifications may rest in part on carriers from these same cohorts, so classification is not used as a
primary predictor.

**Shown in.** Table S2; Figure S4; Figure 2.

**Code.** `rules/clinvar_group.py`; matching in `ingest/clinvar.py`.

## Not used as predictors

**Rule.** The Bayesian LQT2 penetrance estimate for each variant is not used as a predictor in any model.
AlphaMissense scores are carried in the dataset but are not used in any reported model.

**Reason.** The penetrance estimate was derived in part from carriers in these same cohorts, so using it to predict
their events would be circular.

## Software and verification

Cox models are fitted in Python with lifelines (Efron ties). The primary model and several sensitivity models are
refitted in R with the survival package (Efron ties), and a run stops if the hazard ratios disagree beyond a stated
tolerance. The variant bootstraps for the primary C-index and for the refitted held-out-site interval run in R.
Random seeds for every resampling and imputation step are fixed, so a rerun on the same platform reproduces the same
draws. A reported number changes only through a recorded decision or an answered site query, with a new release
number and an entry in `CHANGELOG.md`.
