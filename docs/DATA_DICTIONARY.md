# Data dictionary

This document describes every input table the pipeline reads, the private configuration it needs, and the tables it
writes. Inputs are named by the key they carry in the input configuration, not by the file names used at the sites.
Column names are given exactly as they appear in the files, because the parsers rely on them; the synthetic files
reproduce the same layout. No value from a clinical record appears here.

Units: ages and durations in years, QTc in milliseconds, dates as calendar dates. "Text markers" are the non-numeric
entries that the parsers recognise in otherwise numeric columns. Loss of function is expressed from 0% (wild type) to
100% (no function); on the model scale one unit is 10 percentage points.

## Clinical inputs (private; synthetic copies are generated for the public run)

### `mayo_workbook` -- USA site, Mayo Clinic

Excel workbook, sheet `Indel and Missense KCNH2`, one header row, one row per carrier. Read when the follow-up
windows, the QTc at entry and the auxiliary ECGs for QTc imputation are derived.

| Column | Meaning | Type and coding |
| --- | --- | --- |
| `MAYOID` | Site record identifier | text |
| `Date of birth` | Date of birth; used only to compute ages | date |
| `Sex` | Sex | `Female`, `Male` |
| `1st Gene` ... `4th Gene` | Gene of each reported variant; trailing spaces occur | text |
| `1st Amino Acid` ... `4th Amino Acid` | Protein change paired with the gene in the same slot, HGVS three-letter form (`p.Xaa123Yaa`) | text |
| `Date of Diagnosis` | Date of diagnosis of long QT syndrome | date |
| `First Date <clinic code> Visit ` | First visit to the specialist clinic; the header carries the clinic's code and ends in a space | date |
| `Last Date Mayo Followup` | Last follow-up at the site | date |
| `Treatment before Mayo (Yes/No)` | Treated before the first visit | `Yes`, `No` |
| `1st QTc` ... `7th QTc` | QTc of ECG slot k | ms |
| `1st QTc Date` ... `7th QTc Date` | Date of ECG slot k; a few cells hold text that needs a recorded correction | date or text |
| `1st QTc prolonging meds?` ... `7th QTc prolonging meds?` | QT-prolonging drug at ECG slot k | `Yes`, `No` |
| `First Treatment Start Date`, `2nd Treatment Start Date` ... `5th Treatment Start Date` | Start of regimen k | date or text |
| `First Treatment (name)`, `2nd Treatment (name)` ... `5th Treatment (name)` | Regimen k. A beta-blocker is a name ending in `olol` or `alol`, or the token `BB`. An explicit untreated or no-beta-blocker entry ends a course; device-only entries do not | text |
| `1st Event Date ` ... `18th Event Date` | Date of cardiac event k; the first header ends in a space | date or text |
| `1st Event Type (syncope, seizure, SCA,TdP, VF)`, `2nd Event Type (syncope, seizure, SCA)` ... `18th Event Type (syncope, seizure, SCA)` | Type of event k: syncope, seizure, sudden cardiac arrest, torsades de pointes, ICD shock, VF-terminating shock and similar | text |

### `mayo_workbook_probands` -- USA site, processor input

The same workbook with one extra column, `Proband/Family`, after `Sex` (proband, or related to an affected family
member). It is read by the USA site processor, which writes `usa_processed`.

### `milan_workbook` -- Italian site, Istituto Auxologico Italiano

Excel workbook, sheet `Foglio1`, one header row, one row per treated carrier.

| Column | Meaning | Type and coding |
| --- | --- | --- |
| `ID` | Site record identifier; lower-cased by the code | text |
| `kcnh2_nucleotide_change` | cDNA change, written without `c.` | text |
| `kcnh2_aminoacid_change` | Protein change, one-letter form | text |
| `Proband/Family Member` | Proband or family member | `P`, `F` |
| `Sex` | Sex | `M`, `F` |
| `Age at diagnosis/yrs` | Age at diagnosis | years |
| `Basal QTc` | QTc before therapy | ms |
| `Cardiac Event at any time` | Any cardiac event | 1, 0 |
| `Age at first CE`, `Type of first CE` | First cardiac event: age and type | years; text |
| `Age at BB` | Age at the start of beta-blocker therapy; may be stored as text | years |
| `Type of BB` | Beta-blocker at the start of therapy | text |
| `Age at BB Stop` | Age at a documented stop | years, or `On going` |
| `CE on BB` | Cardiac event during therapy | 1, 0 |
| `Age at first CE on BB`, `Type of CE on BB`, `TYPE of BB at CE` | First event during therapy: age, type, drug | years; text; text |
| `QTc at CE` | QTc at that event; may hold text, such as a threshold typed as text | ms or text |
| `QTc on BB` | QTc during therapy | ms |
| `ICD`, `Age at ICD` | ICD implanted; age | 1, 0; years |
| `LCSD`, `Age at LCSD` | Left cardiac sympathetic denervation; age | 1, 0; years |
| `Age at last FU` | Age at last follow-up | years |

### `japan_return_march`, `japan_return_november` -- Japanese sites

Two Excel workbooks with the same source records, sheets `KCNH2_Collaboration_Data` (one header row, one row per
source record) and `Instructions`. Records are keyed on `Center_Study_Name` and `Study_ID`. The November workbook
revises clinical entries and adds one column; release 2.13 uses the November workbook, and the March workbook is
read to list the changes. Text markers: `―` (no follow-up recorded), `unknown`, `none`, and free text in QTc cells.

| Column | Meaning | Type and coding |
| --- | --- | --- |
| `REDCap ID` | Registry record identifier | text, or `none` |
| `施設Local ＃` | Centre's local number | integer or text |
| `34-5-1d. β遮断薬　投与開始年齢` | Registry's own age at the start of beta-blocker therapy (November workbook only, hidden column); compared with `Age_at_BB_Start` | years |
| `Family`, `Family_ID` | Family identifiers | integer or text |
| `Study_ID` | Study number within the centre; numbers reused at different centres are made unique by the code | integer |
| `Center_Study_Name` | Centre | `NCVC`, `SUMS`, `Shiga-new` |
| `Variant` | Variant as written by the centre (cDNA and protein, or protein with cDNA in brackets) | text |
| `Nucleotide`, `WT_AA`, `Residue_Number`, `Mutation`, `Mutation_2`, `Protein` | Parsed variant fields; blank for one centre | text, integer |
| `Study_Priority` | Variant class requested | `Priority 1: Missense`, `Priority 2: Nonsense/Truncating` |
| `Clinical_LQTS_Diagnosis` | Clinical diagnosis of long QT syndrome | `Yes`, `No` |
| `Proband` | Proband or family member (mixed case) | text |
| `Age_at_Diagnosis` | Age at diagnosis | years |
| `Sex_Male_1` | Sex | 1 male, 0 female |
| `ICD_Placed` | ICD implanted | 1, 0, or text |
| `QTc_Baseline_Pre_BB` | QTc before therapy | ms or text |
| `QTc_on_Beta_Blocker` | QTc during therapy | ms or text |
| `Beta_Blocker_Name` | Drug; an arrow between names records a sequence, and the first name is the starting drug | text |
| `Age_at_BB_Start` | Age at the start of beta-blocker therapy | years or text |
| `Age_at_1st_Event_Post_BB` | Age at the first event after the start of therapy | years |
| `Age_at_Last_Follow_up` | Age at last follow-up | years or text |
| `Age_at_Appropriate_ICD_Shock` | Age at the first appropriate ICD shock | years |
| (unnamed final column) | Site note | text |

`japan_receipt` (JSON) records, for each Japanese workbook, its role, row count and SHA-256 checksum.

### French site, Bichat Hospital

`bichat_full_original` -- the registry of all carriers. Excel workbook, sheet `KCNH2 Variant Carrier List`, with two
header rows: a group row (`KCNH2 Variant`, `Cardiac Events `, `ICD`, `Measured QTc`, `Medications (all used)`) and
the column row below it. The code reads data rows from the third row on, by column position. A second sheet, `Data
Dictionary`, describes the fields. Text markers: `data missing`, `non available`, `birth`, `repetition`, `aborted`,
`on going`.

| Position | Column | Meaning | Type and coding |
| --- | --- | --- | --- |
| 0-2 | `Study_ID`, `Center_Study Name`, `ID` | Identifiers and centre | text |
| 3-4 | `Nucleotide`, `Protein` | Variant as written (`c.1234 G>A`, `p.Xaa 123 Yaa`) | text |
| 5-8 | `Asymtomatic Carrier`, `Proband`, `Age at diagnosis`, `Sex` | Carrier status, proband status, age, sex | yes or no; yes or no; years; `F`, `M` |
| 9-15 | `Age at first event`, `Total`, `Events per year`, `Events on β-blockers`, `Ventricular Tachycardia`, `Syncopal events`, `SCD` | Event history | years; counts; per year; text |
| 16-18 | `Placed`, `Age at placement`, `Appropriate Shocks` | ICD | text; years; count |
| 19-21 | `Min`, `Max`, `baseline` | QTc | ms |
| 22-33 | `name`, `Age started`, `Duration` (four times) | Up to four drugs | text; years; years |

`bichat_events` -- the longitudinal records returned for treated carriers. Excel workbook, one sheet, one header row.

| Column | Meaning | Type and coding |
| --- | --- | --- |
| `cohort`, `patient_id`, `variant_id` | Site, record identifier, protein change in one-letter form | text |
| `sex` | Sex | `F`, `M` |
| `age_diagnosis_bblock` | Age at diagnosis | years |
| `qtc` | QTc used by an earlier version of the pipeline | ms |
| `age_event_or_followup_bblockers` | Age at the first event during therapy, otherwise at last follow-up | years |
| `had_event_on_bblockers` | Event during therapy | 1, 0 |
| `duration_bblock_to_event_censoring` | Time from start to event or censoring, as computed by the site (end age minus diagnosis age) | years |
| `bblocker_name`, `bblocker_age_started`, `bblocker_duration` | First beta-blocker: name, age at start, duration; start ages may be text (`birth`, a number of months or days) | text; years or text; years |
| `med_2_name` (with copies suffixed `.1` to `.3`), `med_2_age_started`, `med_2_duration`, `med_3_*`, `med_4_*` | Later drugs: name, age at start, duration | text; years |
| `icd_placed`, `age_at_icd_placement`, `appropriate_shocks` | ICD | text; years; count or text |
| `proband`, `asymptomatic_carrier` | Proband status, carrier status | yes, no |
| `ventricular_tachycardia`, `syncopal_events`, `scd`, `total_events`, `events_per_year` | Event history | counts or text |
| `qtc_min`, `qtc_max`, `qtc_baseline`, `qtc_after médication` | QTc minimum, maximum, before therapy and during therapy | ms or text |
| `study_id`, `center_study_name` | Identifiers | text |
| `nucleotide_orig`, `protein_orig`, `nucleotide_rev`, `protein_rev` | Variant as in the registry and as revised | text |

`bichat_variant_questions` -- the site's answers to variant-identity queries. Same layout as the registry; identifier,
cDNA and protein in columns C to E from the third row. The original text is struck through and the answer follows it
in the same cell.

`bichat_receipt` (JSON) records the SHA-256 checksum of each French file.

### Intermediate inputs

| Key | Content |
| --- | --- |
| `usa_processed` | The USA workbook in the harmonised layout (below), written by the USA site processor |
| `japan_processed` | The Japanese workbook in the harmonised layout, written by the Japanese site processor; one file per return |
| `france_processed` | The French returned records in the harmonised layout, plus `qtc_on_bb` and `qtc_source` (`on_bb`, `baseline`, `missing`); only `qtc_source` is read |
| `legacy_combined_fr_it` | An earlier harmonised table; its French and Italian rows are read by the harmonisation step |

## Variant-level inputs

### `variant_features` -- one row per variant

Built by the variant-feature stage from the sources listed below. Rows are keyed on `var`; when a variant appears more
than once, the first row is used.

| Column | Meaning | Type and coding |
| --- | --- | --- |
| `var` | Variant, one-letter form (`A561V`) | text |
| `peak_tail` | Peak tail current dysfunction: 0 (wild-type current) to 4 (no current); percent of wild type limited to 0-100, then (1 - fraction) x 4 | 0-4 |
| `traff_score` | Trafficking dysfunction on the same 0-4 scale | 0-4 |
| `score_SE` | Standard error of the trafficking score, percent scale; scores with a missing standard error or one of 20 or more are dropped | percent |
| `am_pathogenicity` | AlphaMissense score; carried, not used by any reported model | 0-1 |
| `clinvar`, `clinvar.description` | ClinVar class from an older extract (1 = pathogenic or likely pathogenic) and its label; superseded by the frozen snapshot | 1, 0; text |
| `gnomad.v4` | gnomAD v4 allele count; not used by any model | integer |
| `LQT2_penetrance_adj` | Bayesian LQT2 penetrance estimate; never used as a predictor, and withheld from the public files [TBD] | 0-1 |

Sources of `peak_tail`, in order of precedence (a variant takes its value from the first source that has it): the main
automated patch-clamp data set (`var`, `peak_tail` in percent of wild type); a data set recorded at 50 mV (`var`,
`peak_tail` as a fraction of wild type, multiplied by 100); a data set of variants from a population database (`var`,
`peak_tail` as a fraction, multiplied by 100); and a 215-variant workbook (`unique missense indel`, parsed to one-letter
form, and `% WT`).

Source of `traff_score`: a table with `score` (cell-surface expression, percent of wild type), `score_SE`, `var` and
`type` (`missense`, `synonymous`, `nonsense`).

### `alphamissense_kcnh2`

Tab-separated table with `uniprot_id`, `protein_variant`, `am_pathogenicity` and `am_class`, for UniProt Q12809. It
also supplies the reference residue at each position, which the scope rule uses to confirm a missense label.

### `clinvar_snapshot`

Gzip-compressed JSON of the public ClinVar records for KCNH2, retrieved in October 2026 and frozen for the analysis;
committed as `reference/clinvar_kcnh2_20261015.json.gz`.
Top-level keys: `retrieved_utc`, `query`, `source`, `count` and `records`. Each record, keyed by ClinVar identifier,
holds `accession_version`, `title` (for example `NM_000238.4(KCNH2):c.... (p....)`) and `germline_classification`
with `description`, `review_status` and `trait_set` (a list of `trait_name`).

### `penetrance_table` (private)

Per-variant output of the LQT2 penetrance model: `var`, `gnomad.v4`, `p_mean_w`, `LQT2_penetrance_adj`, `prior_mean`,
`alpha_revised`, `beta_revised`. It was estimated in part from carriers in these cohorts, is not used by any model and
is not released.

## Private configuration

`inputs` -- one entry per input key: `path`, `sha256` and `role`. The public example file has the keys and roles,
with placeholder paths and no checksums.

`corrections registry` -- one entry per record-level correction or exclusion, with the fields `row` (registry row
identifier), `table`, `category`, `site`, `centre`, `record`, `field`, `source_value`, `used_value`, `used_unit`,
`code`, `reason`, `evidence` and `decided_in` (release). Categories: `date_fix`, `duplicate_record`,
`exclusion_not_kcnh2`, `qtc_text`, `start_age_text`, `exclusion_untreated`, `variant_label`, `exclusion_second_gene`,
`exclusion_label_mismatch`, `sensitivity_exclusion`, `source_row_not_carried`, `added_from_source`, `start_inferred`,
`stop_documented`, `stop_inferred`, `source_value_fix`, `variant_note`, `sensitivity_drop` and `site_response`. The code checks each `source_value` against the
raw cell before applying it and reports only counts by category and site. The public synthetic registry uses the same
schema with invented records.

## Outputs

### Registry inventory -- one row per registry carrier (private)

| Column | Meaning |
| --- | --- |
| `cohort` | Site: `france`, `italy`, `japan`, `usa` |
| `patient_id` | Site record identifier |
| `variant_id` | Analysis variant label, one-letter form |
| `source_protein`, `source_nucleotide` | Variant as written by the site |
| `is_missense`, `is_inframe`, `initiator_substitution` | Variant class flags |
| `explanatory_second_variant`, `second_variant_evidence`, `additional_variant_note` | Additional-variant exclusion and its evidence |
| `documented_treatment` | A start of beta-blocker therapy is documented |
| `historical_event`, `historical_status_unknown`, `historical_asymptomatic` | French registry: event history during therapy, unknown status, asymptomatic carrier |
| `returned` | French registry: the carrier has a returned longitudinal record |
| `bichat_reported_protein`, `bichat_reported_cdna`, `bichat_identity_status` | French site answer on variant identity, and its status (`confirmed`, `unresolved`) |
| `variant_scope_ok`, `peak_tail_measured`, `identity_unresolved` | Label is valid; peak tail current measured; identity unresolved |
| `in_scope`, `scope_exclusion` | Passes the genetic scope; reason when it does not |

### Analysis dataset -- one row per patient followed during treatment (private)

542 rows at release 2.13. Columns 1 to 40 follow the harmonised layout of the site processors; the remaining columns
are added by the later build steps. Model inputs are `duration`, `event`, `sex_numeric`, `qtc_per_10ms`, `peak_tail`,
`traff_score`, `cohort`, `variant_id`, `entry_age`, `age_per_10y`, `treatment_clock_entry`, `duration_ignore_stops`,
`event_ignore_stops`, `prior_event_any`, `clinvar_binary`, `included_primary` and `included_common`. Many other
columns are carried for traceability and are not used by the current models.

Harmonised layout:

| Column | Meaning | Type and coding |
| --- | --- | --- |
| `cohort` | Site | `france`, `italy`, `japan`, `usa` |
| `variant_id` | Analysis variant label, one-letter form | text |
| `patient_id` | Site record identifier | text |
| `sex` | Sex | `F`, `M` |
| `age_diagnosis_bblock` | Age at diagnosis | years |
| `qtc` | QTc carried from an earlier harmonised table; not used | ms |
| `age_event_or_followup_bblockers` | Age at the first event during therapy or at last follow-up (sites with ages) | years |
| `had_event_on_bblockers` | Event during therapy in the source record | 1, 0 |
| `duration_bblock_to_event_censoring` | Duration as supplied or derived under an earlier definition; not used | years |
| `bblocker_name`, `bblocker_age_started`, `bblocker_duration` | First beta-blocker: name, age at start, duration | text; years; years |
| `med_2_name` ... `med_4_duration` | Later drugs: name, age at start, duration | text; years; years |
| `icd_placed`, `age_at_icd_placement`, `appropriate_shocks` | ICD fields | 1, 0; years; count or text |
| `proband`, `asymptomatic_carrier` | Proband and carrier status as coded by each site | text |
| `ventricular_tachycardia`, `syncopal_events`, `scd`, `total_events`, `events_per_year` | French event-history fields | counts or text |
| `qtc_min`, `qtc_max` | QTc minimum and maximum (French records) | ms |
| `qtc_baseline` | QTc before therapy; the auxiliary variable for QTc imputation at France, Italy and Japan | ms |
| `study_id`, `center_study_name` | Study number and centre | text |
| `nucleotide_orig`, `protein_orig`, `nucleotide_rev`, `protein_rev` | Variant as written and as revised | text |

Columns added by the build:

| Column | Meaning | Type and coding |
| --- | --- | --- |
| `treatment_before_mayo` | USA: treated before the first visit | `Yes`, `No` |
| `time_zero_source` | Source of the start of therapy | `bb_start_date`, `bblocker_age_started`, `japan_construction` |
| `qtc_all`, `qtc_all_source` | Any available QTc and its source under an earlier definition | ms; `on_bb`, `on_bb_before_end`, `on_bb_after_event`, `pre_treatment`, `after_bb_stop`, `none` |
| `qtc_onbb` | QTc during therapy at France, Italy and Japan; the target of QTc imputation there | ms |
| `duration_on_tx`, `event_on_tx`, `duration_itt`, `event_itt` | Follow-up and event under the earlier beta-blocker window, with and without censoring at a stop | years; 1, 0 |
| `v2_exclusion_reason`, `v2_exclusion_code`, `v2_flags` | Exclusion reason and code (blank for every patient in this table) and build notes | text |
| `v2_bb_start_date`, `v2_event_date`, `v2_event_type`, `v2_end_date`, `v2_bb_stop_date` | USA dates under the earlier beta-blocker window | date; text |
| `v2_tie_half_year` | 1 if a same-year duration had been set to half a year; 0 for every patient | 1, 0 |
| `variant_id_clean`, `var`, `var_clean` | Keys used to match the variant table | text |
| `gnomad.v4`, `clinvar`, `clinvar.description`, `score_SE`, `am_pathogenicity` | Carried from `variant_features` | as there |
| `peak_tail` | Peak tail current loss, model scale: `peak_tail_raw` / 0.4, so one unit is 10 percentage points | 0-10 |
| `traff_score` | Trafficking loss, model scale | 0-10 |
| `LQT2_penetrance_adj` | Penetrance estimate x 10; not used | 0-10 |
| `peak_tail_raw`, `traff_score_raw`, `LQT2_penetrance_adj_raw` | The same on the source scales | 0-4; 0-4; 0-1 |
| `sex_numeric` | Sex | 1 male, 0 female |
| `qtc_original_ms` | QTc used by the model before limiting | ms |
| `qtc_was_winsorized` | QTc was limited to 300 to 600 ms | 1, 0 |
| `qtc_per_10ms` | QTc limited to 300 to 600 ms, divided by 10 | per 10 ms |
| `bichat_reported_protein`, `bichat_reported_cdna`, `bichat_identity_status` | French site answer on variant identity | text |
| `duration` | Time from the start of follow-up to the first event, a documented stop or the last follow-up | years |
| `event` | First breakthrough event during follow-up | 1, 0 |
| `eligible`, `ever_bb` | Eligible for follow-up; ever treated (true for every row) | true, false |
| `exclusion` | Exclusion reason (blank for every row) | text |
| `window_basis` | Text describing the follow-up window used for the site | text |
| `clinic_entry_verified` | Entry is a dated specialist visit (USA) | true, false |
| `qt_measurement_basis` | Text describing the QTc source for the site | text |
| `entry_age` | Age at the start of follow-up | years |
| `age_at_analysis_entry` | Age at entry under the earlier specialist-care definition; differs from `entry_age` for some USA patients; not used | years |
| `source_excel_row` | Row of the source workbook (private traceability) | integer |
| `first_mayo_date`, `last_mayo_followup`, `available_followup` | USA first visit, last follow-up, and the time between them | date; date; years |
| `event_date`, `event_slot`, `event_type` | USA first event under the earlier specialist-care window: date, slot, type | date; text; text |
| `prior_event`, `same_day_events` | USA: event on or before the first visit (superseded flag); number of events on the visit date | 1, 0; count |
| `qtc_date`, `qtc_lag_days` | USA: date of the entry ECG; days from that ECG to the start of follow-up | date; days |
| `qtc_delayed`, `qtc_delayed_date`, `delayed_entry` | USA, earlier delayed-entry check: the entry ECG or, failing that, the first later ECG before the end of follow-up; its date; years from the first visit to it | ms; date; years |
| `index_events_not_counted` | USA, earlier specialist-care window: events on the day a beta-blocker was first started, not counted as outcomes | count |
| `eligible_before_scope`, `is_missense`, `explanatory_second_variant`, `in_scope`, `scope_exclusion`, `additional_variant_note`, `is_inframe`, `peak_tail_measured`, `identity_unresolved` | Genetic scope flags, as in the registry inventory | true, false; text |
| `clinvar_description` | ClinVar classification from the frozen snapshot | text |
| `clinvar_analysis_group` | Analysis group | `P/LP`, `Reference (0)`, `Unresolved allele identity`, `Unresolved source identity` |
| `clinvar_binary` | 1 pathogenic or likely pathogenic; 0 otherwise; blank when the identity is unresolved | 1, 0 |
| `clinvar_match_basis` | How the record was matched | `exact NM_000238 cDNA`, `NM_000238 protein only`, `NM_000238 protein only; multiple nucleotide alleles`, `cDNA/protein disagreement; candidate record not assigned`, `no matched canonical record` |
| `clinvar_accessions`, `clinvar_review_status`, `clinvar_conditions`, `clinvar_candidate_count`, `clinvar_candidate_descriptions`, `clinvar_snapshot_utc` | Matched records and their details; time of the snapshot | text; count; timestamp |
| `clinvar_legacy`, `clinvar.description_legacy` | Class from the older extract | 1; text |
| `included_primary` (and its copy `included_strict`) | In the primary analysis cohort: sex, QTc and peak tail current available and positive follow-up | true, false |
| `included_common` | In the primary cohort with trafficking measured | true, false |
| `key` | Patient key, `site:record` | text |
| `age_per_10y` | `entry_age` / 10 | per 10 years |
| `duration_ignore_stops`, `event_ignore_stops` | Follow-up and event without censoring at a documented stop | years; 1, 0 |
| `treatment_clock_entry` | Years from the start of the documented course to the start of follow-up (USA); 0 elsewhere | years |
| `qtc_on_prescription` | USA: entry ECG dated after the start of the course; true elsewhere | true, false |
| `entry`, `exit`, `course_start`, `course_stop` | USA: start and end of follow-up and of the documented course | date |
| `qualifying_events_on_start_days` | USA: events on a course start date, not counted as outcomes | count |
| `courses_during_followup` | USA: documented courses overlapping specialist follow-up | count |
| `bb_agent_at_start` | Beta-blocker at the start of therapy | `acebutolol`, `atenolol`, `bisoprolol`, `carteolol`, `carvedilol`, `metoprolol`, `nadolol`, `nebivolol`, `propranolol`, `unnamed beta-blocker` |
| `bb_two_agents_same_start_date`, `bb_later_agents` | Two agents started on the same date; agents recorded later | true, false; text |
| `prior_event_before_start`, `prior_event_on_start_day` | USA: cardiac event before, or on the day of, the start of the documented course | true, false |
| `prior_event_any` | Cardiac event before therapy (USA and Italy only; blank elsewhere) | 1, 0 |
| `age_at_1st_event_post_bb`, `age_at_appropriate_icd_shock`, `age_at_last_fu` | Japanese return: ages at first event, first appropriate shock and last follow-up | years |

### Aggregate release (public, `aggregates/`)

Written by steps 11b and 12 and committed with the code. The display renderers read only these files.

| File | Content |
| --- | --- |
| `display_values.json` | Every number printed in Tables 1, 2, S1-S3, Figures 1-3, S1-S5, their legends and table notes. Top-level keys: `fits` (one block per reported hazard ratio: `n`, `events`, `variants`, `hr`, `lower`, `upper`, `p` and the variant-cluster robust interval), `interaction` (reported test and site-stratified sensitivity test), `assays`, `flow` (per site), `models` (every term of every displayed Cox model: `coef`, `se`, `hr`, `lower`, `upper`, `z`, `p`, log-likelihood, C-index), `tests` (`primary_lr`, `multivariable_lr`), `discrimination`, `multivariable`, `kaplan_meier` (cut points, numbers at risk, risks and log-rank tests at the printed times), `qtc_subgroups` (Figure S5, exploratory), `tables` (printed cells of the tables; medians, quartiles and person-years stored at the printed precision), `legend_counts`, `definitions`, `text_values` (numbers quoted in the article text that no display item prints: the proportional-hazards tests of the primary model), `checks`, `r_verification` (summary) |
| `km_curves_grid.csv` | `grouping` (`tertile_primary`, `tertile`, `qtc_subgroup`), `group` (third of peak tail current loss), `year`, `survival`, `lower`, `upper`: the Kaplan-Meier step function and its pointwise 95% limits at t = k/20 years from 0 to 15 years |
| `model_terms.csv` | `model`, `term`, `n`, `events`, `variants`, `strata`, `entry`, `log_likelihood`, `concordance`, `coef`, `se`, `hr`, `lower`, `upper`, `z`, `p`: every term of every displayed Cox model (lifelines, Efron ties) |
| `r_verification.csv` | The same models refitted in R (survival, Efron ties): Python and R estimates of each term side by side, their differences and `within_tolerance` |
| `MANIFEST.json` | SHA-256, size and description of each file; the Kaplan-Meier grid; software versions |

The intermediate outputs of step 11 (`figure_values.json` and the Kaplan-Meier tables at every event and censoring
time) stay private, because the step functions at exact times are close to patient level. Patient-linked quality
control outputs, such as the cell-by-cell list of changes between the two Japanese returns and the list of site
queries, are also kept private.
