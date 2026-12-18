# Changelog

This file records the analytic decisions from the first frozen specification (release 2.0) to the current release
(2.13). Each entry gives the decision date, what changed, why, and the effect on the headline estimate where it was
recorded. All dates are in 2026. The headline estimate is the hazard ratio (HR) per 10 percentage points of peak tail
current loss, adjusted for sex and QTc, with its 95% confidence interval and the events/patients of the model. The
rules in force at release 2.13 are stated in `ANALYSIS_RULES.md`.

| Release | Decision date | Events/patients | HR (95% CI) |
| --- | --- | --- | --- |
| v1 | before October | 77/560 | 1.310 (1.114-1.541) |
| 2.0 | 4 October | 86/590 | 1.241 (1.082-1.424) |
| 2.1 | 5 October | 87/595 | 1.232 (1.075-1.411) |
| 2.2 | 6 to 8 October | 72/466 | 1.299 (1.108-1.524) |
| 2.3 | 8 October | 50/466 | 1.457 (1.166-1.820) |
| 2.4 | 14 October | 50/464 | 1.452 (1.161-1.815) |
| 2.5 | 15 October | 50/463 | 1.447 (1.158-1.808) |
| 2.6 | 15 October | 50/464 | 1.452 (1.161-1.815) |
| 2.7 | 15 October | 50/464 | 1.452 (1.161-1.815) |
| 2.8 | 15 October | -- | 1.451 (1.159-1.815) |
| 2.9 | 19 October | 49/454 | 1.445 (1.155-1.807) |
| 2.10 | 19 October | supporting analyses; primary unchanged | -- |
| 2.11 | 23 October | 49/426 | 1.447 (1.163-1.801) |
| 2.12 | 19 November | 49/427 | 1.444 (1.161-1.796) |
| 2.13 | 2 December | 51/440 | 1.454 (1.171-1.805) |

## v1

The analysis as first reported gave HR 1.310 (1.114-1.541) in 77/560. An audit of the full pipeline in early October
found errors in how the site files had been processed. They are listed under 2.0.

## 2.0 -- 4 October: first frozen specification

**What changed.** The analysis was written down as a specification and every step was implemented from it. The
audit corrected the following. USA events are read from all 18 dated event entries; only the first six had been
read. The start of therapy at the USA site is the first regimen that is a beta-blocker; the first regimen of any
kind had been used. Events on the day therapy started are no longer counted at the USA site. Carriers never treated
with a beta-blocker are excluded. Follow-up starts at the start of therapy at every site; France and Italy had been
timed from diagnosis. Japanese variants are parsed from the free-text variant field when the protein field is blank.
Japanese study numbers reused at different centres are made unique, and three duplicate records are dropped. French
start ages written as text are parsed, and untreated French carriers are excluded. Variant labels that failed to
match the assay table are corrected. Date-entry errors in the USA workbook are corrected, each with a recorded
reason. Carriers with a clearly pathogenic variant in another long QT syndrome gene are excluded (five carriers).
Every source record receives an exclusion code or is eligible. The primary model used all available QTc values, with
QTc on therapy as a sensitivity analysis.

**Why.** The audit found that these steps had been implemented incorrectly or differently between sites.

**Effect.** HR 1.241 (1.082-1.424), 86/590; with QTc on therapy, 1.423, 54/453. Step by step from v1: fixes at
France, Italy and Japan, 1.32 (82/608); USA carriers never on therapy removed, 1.31 (81/586); USA events and timing
re-derived from the dates, 1.20 (88/595); carriers with a second-gene pathogenic variant removed, 1.24 (86/590).
Four independent implementations, written from the specification and the source workbooks without access to the
pipeline code, reproduced the analysis set carrier by carrier, after the wording of one QTc rule was clarified.

## 2.1 -- 5 October

**What changed.** When a beta-blocker is recorded without a start age, the start recorded for another beta-blocker
is used; the age at diagnosis is used only when no start is recorded at all. Only French records were affected. A
first reading of the rule, which used the age at diagnosis whenever the first-listed beta-blocker lacked a start,
was replaced the same day.

**Why.** A recorded start of therapy is preferred to an imputed one.

**Effect.** HR 1.232 (1.075-1.411), 87/595; with QTc on therapy, 1.403, 55/458.

## 2.2 -- 6 to 8 October

**What changed, 6 October.** Follow-up is censored at a documented stop of beta-blocker therapy. Follow-up that
ignores stops became a sensitivity analysis. At the USA site an ECG after a documented stop no longer counts as on
therapy. At the sites with whole-year ages, a stop in the year therapy started counts as a same-year tie. Effect: HR 1.223 (1.069-1.400), 87/595.

**What changed, 7 October.** The primary model uses QTc recorded on therapy. At the USA site an ECG on therapy could
follow the event when no earlier one existed; this was replaced in 2.3. Effect: HR 1.308 (1.116-1.533), 74/474.

**What changed, 8 October.** An event on the day therapy starts is the indication for treatment, not an outcome. The
USA site already counted only events after the start date; 22 such events in 21 carriers are not counted and the
carriers are followed forward. At France, Italy and Japan, where events are recorded as ages in whole years, 54 carriers whose event or last follow-up fell in the
year therapy started are excluded; before this change they had been given half a year of follow-up and their events
counted. A French second-drug entry that reads "none" is no longer read as a stop of therapy. Effect: HR 1.299
(1.108-1.524), 72/466.

**Why.** The question concerns events during therapy, and the sites do not record events after a stop. QTc on
therapy describes the patient while exposed. Counting the presenting event would treat the reason for starting
therapy as a failure of therapy. With whole-year ages, removing only the events would select on the outcome, so the
whole tied group is excluded.

## 2.3 -- 8 October

**What changed.** USA follow-up runs from the first Mayo Clinic specialist visit to the last Mayo Clinic follow-up,
irrespective of treatment, counting events strictly after the visit. The USA QTc is the latest dated ECG on or before
that visit. Seizures recorded by the site are kept as events, on the working assumption that the site attributed them
to long QT syndrome. France, Italy and Japan keep their beta-blocker windows as unverified proxies for entry into
care. An exploratory recovery of further French follow-up records from the original French registry was examined and
not adopted, because it could not repair the ascertainment of French outcomes.

**Why.** The change followed a review of USA events that preceded referral. Rohatgi et al. (J Am Coll Cardiol 2017) counted
events after the first specialty-centre evaluation. The revision was made after the first analyses; it was not a prespecified endpoint.

**Effect.** HR 1.457 (1.166-1.820), 50/466. Most USA events had occurred before the first specialist visit. On the
same 184 USA carriers with the same covariates, the window change alone reduced the USA events from 26 to 11 and
raised the USA HR from 1.304 to 2.398.

## 2.4 -- 14 October

**What changed.** At the USA site, four carriers with a definite disease-causing variant in another gene and three
records whose KCNH2 label matches the KCNQ1 reference residue are excluded. At France, Italy and Japan the start of therapy is taken as the start of care at the site, and censoring at a
documented stop is kept. Event proportions are reported against each site's full registry. The French follow-up
records were found to come only from patients with symptoms, so they do not give a French event rate. Seizures are
counted as events, as in Rohatgi et al. A supplementary analysis with missing QTc imputed was added. The USA date-entry
corrections were made final; none falls inside the USA observation window.

**Why.** A second disease-causing variant confounds the association, and a label that matches KCNQ1 leaves the gene
uncertain. No site other than the USA records a first-visit, referral or enrolment date, and the sites can correct the
assumption. Missing QTc was concentrated in Japan.

**Effect.** HR 1.452 (1.161-1.815), 50/464.

## 2.5 -- 15 October

**What changed.** France and Japan were restricted to missense variants without a documented explanatory additional
variant. The USA and Italy were unchanged until in-frame variants were decided. ClinVar classifications were refreshed
from a frozen public snapshot.

**Effect.** HR 1.447 (1.158-1.808), 50/463.

## 2.6 -- 15 October

**What changed.** One scope rule at all four sites: missense substitutions, plus in-frame variants with a measured
peak tail current, excluding carriers with a documented explanatory additional variant. ClinVar coding: pathogenic or
likely pathogenic 1; every other class, including conflicting and not provided, 0; matched by cDNA where available.
Descriptive event proportions use follow-up of positive duration.

**Effect.** HR 1.452 (1.161-1.815), 50/464. Patients and values are identical to 2.4.

## 2.7 -- 15 October

**What changed.** Substitutions of the initiator methionine are not missense; registry carriers of such
substitutions left the scope, none of them in the model. An in-frame duplication whose assay label had been read as a
missense substitution was corrected in the variant table, and the site labels were mapped to it; this was a software
defect. The registry carriers this brought into scope had no usable follow-up. The start-day rule was applied to the
USA specialist window. A misspelled protein label was read as the intended substitution. No patient in the model was
affected by these changes.

**Why.** Start-loss variants were judged categorically different from missense substitutions.

**Effect.** None on the model: HR 1.452 (1.161-1.815), 50/464.

## 2.8 -- 15 October

**What changed.** A record whose reported protein change and cDNA describe different substitutions is excluded from
every analysis until the site confirms the variant. The records concerned are listed in the private registry.

**Effect.** HR 1.451 (1.159-1.815).

## 2.9 -- 19 October

**What changed.** Missense variants only, at every site. In-frame variants are excluded even when their peak tail
current was measured. Thirty-one carriers in the site data left the scope; ten had follow-up and nine were in the
model. None had an event.

**Why.** The study population was defined as carriers of missense variants.

**Effect.** HR 1.445 (1.155-1.807), 49/454.

## 2.10 -- 19 October: supporting analyses

**What changed.** A protocol was fixed before any new fit. USA beta-blocker courses were rebuilt from the dated
regimen entries, and follow-up was restricted to documented therapy: entry at the later of the course start and the
first visit, exit at the first event, an explicit stop or the last follow-up. Age at entry was added as a sensitivity
analysis, with checks on a treatment-start time scale with delayed entry and on an attained-age time scale. Core fits
were repeated in R. Pore-region adjustment was deferred. The primary analysis was unchanged.

**Effect.** Documented-prescription cohort, HR 1.447 (1.163-1.801), 49/426; the 2.9 primary with age added, 1.421.

## 2.11 -- 23 October: documented therapy becomes the primary requirement

**What changed.** Follow-up must fall within documented beta-blocker therapy at every site, and the 2.10
documented-prescription cohort became the primary analysis. Relative to 2.9, 35 patients left and 7 entered. Those
leaving were 26 USA patients without documented beta-blocker use, 7 patients whose documented therapy left no
follow-up time (therapy stopped at the first visit or started on the date of last follow-up), and 2 French patients
whose start had been imputed from the age at diagnosis. All 49 patients with events remained.

**Why.** The question concerns events during beta-blocker therapy, and the 2.9 USA window counted follow-up whether
or not therapy was documented.

**Effect.** HR 1.447 (1.163-1.801), 49/426.

**Corrections, 24 October.** The USA definition of a cardiac event before therapy was corrected to an event before or
on the day the documented course started. The earlier flag counted events up to the first visit and so included 11
events during therapy that preceded the first visit; only the prior-event sensitivity analysis was affected. Auxiliary
USA ECGs for QTc imputation were limited to the follow-up window; the imputed HR changed in the fifth decimal.

**Additions, 26 October.** A descriptive clinical illustration was added: 10-year risk at QTc on therapy of 440 to
500 ms, comparing peak tail current above 30% of wild type with 30% or less. The cut-offs were carried over from an
earlier example and were not searched for, and the comparison is unadjusted. Further exploratory analyses of absolute
risk, calibration and ICD-relevant decision curves were run; they are not part of the reported results.

**Additions, 3 November, after a coauthor review.** Pore-region adjustment was added as a sensitivity analysis.
Discrimination at held-out sites was added (now Table S3). An exploratory analysis of severe events at the USA and
Italian sites was run.

## 2.12 -- 19 November

**What changed.** The French site answered the queries about registry records whose protein change and cDNA
disagreed. Records whose answer gives a protein change consistent with its cDNA take the answered label and its assay
values; records whose answer still disagrees remain excluded, as in 2.8. The answers are held in the private registry.
All models, resampling and imputations were refitted.

**Effect.** HR 1.444 (1.161-1.796), 49/427.

## 2.13 -- 2 December

**What changed.** The November return from the Japanese sites replaced the March return. It revised clinical entries
in 59 existing records. Thirty-one QTc values on therapy changed, 29 of them previously blank; seven ages at first
event and seven ages at first appropriate ICD shock were added; start ages, last follow-up ages and drug names were
revised. Where the returned start age differs from the registry's own field, the returned value is used. Japanese
patients followed during treatment rose from 18/116 to 22/132, and Japanese patients in the primary cohort from 9/38 to
11/51. Records of the other sites were unchanged. Remaining questions about individual returned records are with the
site. All figure estimates were rebuilt, and a version of the site interaction test with site-specific baseline
hazards was computed alongside the existing test.

**Effect.** HR 1.454 (1.171-1.805), 51/440.

## 3 December: presentation decisions (no estimate changed)

The likelihood-ratio interaction test with site as a covariate (P = 0.074) is the reported test of heterogeneity
across sites. The test with site-specific baseline hazards (P = 0.049) is reported as a sensitivity analysis.
Cluster-robust P values are not used for interactions, and Japan is described as differing from the other three sites.
A multivariable comparison model was added as Figure 3. Supplementary Figures S2 and S3 exchanged numbers so that the
supplement reads in ascending order: Figure S2 is now the Kaplan-Meier display for all patients followed during
treatment, and Figure S3 the assay comparison. The aggregate values behind the figures and tables are released with
the code.

## 4 December: code restructured by rule (no estimate changed)

Each analysis rule is now implemented once, in a module of `src/kcnh2_breakthrough/rules/` whose docstring states the
rule in force (see `ANALYSIS_RULES.md`, "Code" lines). The code no longer selects rules by release number, and the
rule switches of release 2.2 are gone: the release 2.2 rules are the only behaviour. The release 2.1 cohort files,
which no later step read, are no longer written; step 02 builds the treatment cohort under the rules in force. Rule
sets of releases 2.3 to 2.8 that no step ran any more were removed. Every result file of the pipeline is unchanged.

## 4 December: display items from the aggregate release (no estimate changed)

Every number printed in the tables, figures, legends and table notes is now computed once (step 11b), checked
against an independent R refit of every displayed Cox model, and released as aggregate files in `aggregates/`. The
tables and figures are rendered from those files alone (step 12). An exploratory figure was added as Figure S5:
Kaplan-Meier curves by thirds of peak tail current loss in patients with QTc of 500 ms or less; the threshold was not
pre-specified. The main figures were renumbered by order of first citation in the article: the multivariable models
without and with peak tail current loss are Figure 2, and the hazard ratio by site is Figure 3.

## 18 December: record-level values out of the public code (no estimate changed)

The French site's answers to the variant-identity queries, and the list of records left out before the answers, moved
from the code to the private registry (tables FRANCE_IDENTITY_ANSWER and FRANCE_IDENTITY_UNRESOLVED); the code reads
them as it reads the other record-level corrections. The synthetic registry holds invented answers of the same kind.
Medians, quartiles and person-years in the aggregate release are stored at the precision printed in the tables. The
proportional-hazards tests quoted in the article text were added to the aggregate release (`text_values`).

