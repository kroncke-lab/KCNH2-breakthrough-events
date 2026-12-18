# Files of the repository

One line per file. Python files are described by the first paragraph of their docstring. Steps are run in
order by `make all` (study data) or `make synthetic` (synthetic data); `python tools/run_pipeline.py list` shows them
and the display items each one feeds. Steps 00d, 07, 08 and 09c-09i feed no display item of release 2.13; README.md,
"Display items", names the step, module and function behind each table and figure.

```
.devcontainer/devcontainer.json              Codespaces or VS Code container for redrawing the figures and tables (Python only).
.dockerignore                                Files kept out of the Docker image: data/, results/, run folders.
.github/workflows/reproduce.yml              Redraws every figure and table on GitHub's machines, from aggregates/ and from synthetic data.
.gitignore                                   Files git never tracks: data/, results/, private configuration and tests, run folders.
ANALYSIS_RULES.md                            The rules of the analysis in force at release 2.13, one section per rule.
CHANGELOG.md                                 Dated analysis decisions from the first release to 2.13.
CITATION.cff                                 How to cite the article and this code.
Dockerfile                                   Container with Python 3.12, R 4.4.1 and survival 3.6-4 (built and tested on Linux x86_64).
LICENSE                                      MIT licence for the code.
LICENSE-DATA                                 CC BY 4.0 licence for the aggregate values and the synthetic data.
MANIFEST.txt                                 SHA-256 of every file of this release (check with: sha256sum -c MANIFEST.txt).
Makefile                                     make all | synthetic | figures | displays | check | verify | list.
README.md                                    The study, what is and is not in the repository, how to run it, the display items.
TREE.md                                      This list.
aggregates/
  MANIFEST.json                              Aggregate release of the article: SHA-256 and description of each file, Kaplan-Meier grid.
  display_values.json                        Every number printed in the tables, figures, legends and notes (public).
  km_curves_grid.csv                         Kaplan-Meier curves of Figures 1, S2 and S5 on a 1/20-year grid (public).
  model_terms.csv                            Every term of every displayed Cox model, lifelines (public).
  r_verification.csv                         Every displayed Cox model refitted in R, term by term (public).
config/
  analysis.yaml                              Every analysis constant with its value, unit and reason.
  inputs.example.yaml                        Every input key with its role and a placeholder path (the real file is private).
  inputs.synthetic.yaml                      Input configuration of the synthetic tree, with SHA-256 pins.
fonts/
  LiberationSans-*.ttf                       Liberation Sans 2.1.5, the figure font (regular, bold, italic, bold italic).
  OFL.txt                                    SIL Open Font License 1.1 of the font files.
docs/
  DATA_AVAILABILITY.md                       What data are shared, what is not, and how to request access.
  DATA_DICTIONARY.md                         Input files, columns and output files.
environment.yml                              Conda environment with Python 3.12 and R 4.4.1.
pipeline/
  00_check_france_processed.py               Step 00e: rebuild the processed French file from the site return and check it against the frozen copy.
  00_check_legacy_france_italy.py            Rebuild the archived French and Italian rows read by step 02 and check them against the frozen file (run on demand).
  00_fetch_clinvar.py                        Download a dated, public KCNH2 ClinVar snapshot. No patient data are transmitted.
  00_ingest_japan.py                         Steps 00c and 00d: read a Japanese return into a processed site table.
  00_ingest_mayo.py                          Step 00b: read the USA (Mayo Clinic) workbook into a processed site table.
  00_variant_features.py                     Step 00a: merge the variant-level assay, AlphaMissense and penetrance files into one feature table.
  02_treatment_cohort.py                     Step 02: four-site treatment cohort: corrections, time zero, censoring at a documented stop, index-event rule, exclusion codes.
  03_feature_merge.py                        Step 03: merge variant features into the release 2.2 cohort (only merged_survival_data_cleaned.csv is used later).
  04_first_visit_cohort.py                   Step 04: first-visit cohort (USA follow-up from the first specialist visit), genetic scope, ClinVar groups and its models.
  05_documented_prescription.py              Step 05: documented-treatment windows at the USA site and the supporting analyses, with the R refits.
  06_documented_treatment.py                 Step 06: release 2.11 documented-treatment models (Cox models, PH tests, site interaction, flow, agents).
  07_event_timelines.py                      Step 07: USA event timelines and source audit for the severe-event analysis of steps 08 and 09h (no display item).
  08_severe_events.py                        Steps 08 and 09h: severe-event analysis at the two sites that record event type (no display item).
  09_heldout_sites.py                        Step 09g: discrimination at each held-out site, release 2.12 (no display item).
  09_pore_sensitivity.py                     Step 09f: primary model with a pore-region term, release 2.12 (no display item).
  09_site_response_rerun.py                  Steps 09a-09e and 09i: release 2.12 (French site response applied), run in stages.
  10_analysis_dataset.py                     Step 10: analysis dataset (release 2.13) with the Japanese rows from the second Japanese return.
  11_display_values.py                       Step 11b: every number printed in a display item, in one persisted file (display_values.json), with the R verification of every displayed Cox ...
  11_figure_values.py                        Step 11: every estimate drawn in the figures, with resampling, imputation and the R checks (figure_values.json).
  12_displays.py                             Step 12: write the public aggregate release from the outputs of step 11b, then render every display item (Tables 1, 2, S1-S3; Figures 1-3, S1-S5), ...
pyproject.toml                               Package metadata of kcnh2_breakthrough; pytest settings.
r/
  constants.R                                Analysis constants for the R programs, read from config/analysis.yaml.
  figure_values.R                            Step 11 R checks: refits, cox.zph, left-truncated concordance and three variant-cluster bootstraps.
  fit_documented_prescription.R              Independent R refits of the documented-treatment models and their bootstrap (steps 05 and 09a).
  verify_models.R                            Step 11b: independent R fit of every Cox model whose estimates reach a display item.
reference/
  clinvar_kcnh2_20261015.json.gz             Public ClinVar records for KCNH2 retrieved in October 2026, frozen for the analysis (input clinvar_snapshot).
requirements-lock.txt                        Exact versions of every Python package.
src/
  kcnh2_breakthrough/
    __init__.py                              Analysis code for breakthrough cardiac events in KCNH2 carriers (analysis release 2.13).
    config.py                                Analysis constants of the release, read from config/analysis.yaml.
    dataset/
      __init__.py                            Builders of the analysis datasets, in pipeline order; they apply the rules of kcnh2_breakthrough.rules.
      analysis_dataset.py                    Step 10: the analysis dataset (release 2.13): the Japanese rows rebuilt from the second Japanese return.
      documented_prescription.py             Step 05: documented-treatment windows at the USA site (the rule in force) and the supporting analyses.
      event_timelines.py                     Step 07: dated USA event timelines and an audit of the event and device fields; source files are read only.
      feature_merge_legacy.py                Step 03: join the variant features to the release 2.2 cohort.
      first_visit_cohort.py                  Step 04: first-visit cohort -- the analysis set before documented therapy was required, and its models.
      protocols/
        documented_prescription.md           Protocol of the documented-treatment supporting analyses (release 2.10), fixed before the fits; recorded in the run manifest.
      registry.py                            Registry inventory: one row per carrier of each site, with the genetic-scope flags (Figure S1).
      treatment_cohort.py                    Step 02: four-site treatment cohort (follow-up during beta-blocker therapy, one row per carrier).
    figures/
      __init__.py                            Figure style and the figure renderers; they read aggregate files only.
      aggregates.py                          The public aggregate release: the only input of the display renderers.
      display_figures.py                     Figures 1-3 and S1-S5 and their legends, drawn from the aggregate release only (no model is fitted here).
      display_tables.py                      Tables 1, 2 and S1-S3 with their titles and notes, formatted from the aggregate release only.
      displays.py                            Step 12: the display items (Tables 1, 2, S1-S3; Figures 1-3, S1-S5), their legends and notes, and the review PDF, rendered from the public ...
      numbers.py                             The log of every number printed in a display item, with the key it was read from (numbers_check.md).
      review_pdf.py                          The review PDF of the display items: tables and figures in article order, each followed by its legend or notes.
      style.py                               Figure style of the exploratory plots of step 03 (dataset/feature_merge_legacy.py); no display item uses it.
    harmonise/
      __init__.py                            One schema for the four sites: column names, text parsing and the cohort combiner.
      combine.py                             Cohort combiner: the processed site tables in one schema, one row per carrier.
      text.py                                Parsing of ages, numbers and protein labels written as text in the site files.
    ingest/
      __init__.py                            Read the site workbooks and the variant-level files into tidy tables; parsing only, no analysis rules.
      base.py                                Base classes for cohort-specific processors.
      bichat.py                              Processing logic for the French KCNH2 cohort.
      clinvar.py                             Frozen ClinVar snapshot: matching of the reported variants (cDNA first, else protein) on NM_000238.
      japan.py                               Processing logic for the Japanese KCNH2 cohort.
      mayo.py                                Processing utilities for the Mayo Clinic (USA) cohort.
      merge_covariates.py                    Step 00a: merge the variant-level files into one feature table, keyed by protein variant.
      milan.py                               Processing logic for the Italian KCNH2 cohort from Milan.
      reconstructed_france.py                Step 00e (reconstructed): the France processed file (input key france_processed) from the France events return (input key bichat_events).
      reconstructed_legacy_france_italy.py   Reconstructed check: France and Italy rows of the archived four-site combined file (input key legacy_combined_fr_it), which the treatment-cohort ...
      variant_features.py                    Variant-level assay and annotation files: loading, quality control and the 0-4 dysfunction scales.
    inputs.py                                Input configuration: where each private input file is and which bytes it must have.
    models/
      __init__.py                            Cox models, resampling, imputation and the figure values of each release.
      display_values.py                      Step 11b: every number printed in a display item of release 2.13, persisted in one hashed file.
      documented_treatment.py                Step 06: the documented-treatment analysis -- documented beta-blocker therapy as the primary analysis.
      documented_treatment_resampling.py     Stages of the documented-treatment analysis run separately: QTc multiple imputation, the common-assay variant-cluster bootstrap and the final ...
      documented_treatment_summary.py        Summary of the primary model and of the assay comparison on identical patients (used by the assemble stage).
      figure_values.py                       Step 11: every estimate drawn in the figures of release 2.13.
      heldout_sites.py                       Step 09g: discrimination at held-out sites, release 2.12 (no display item; Table S3 comes from step 11).
      pore_sensitivity.py                    Step 09f: the primary model with a pore-region term, release 2.12 (no display item; see step 11).
      qtc_imputation.py                      Source QTc fields of the non-USA sites and the QTc multiple-imputation model.
      severe_events.py                       Steps 08 and 09h: severe-event analysis at the two sites that record event type (no display item).
      site_response_rerun.py                 Steps 09a-09e and 09i: release 2.12, the documented-treatment analysis with the French site's answers applied.
      specifications.py                      Every Cox model whose estimates reach a display item of release 2.13, as data.
    paths.py                                 Root of the working tree. Results and relative input paths are resolved against it.
    private_registry.py                      Loader of the private record-level corrections registry (public schema, private content).
    rules/
      __init__.py                            Analysis rules, one module per rule; each docstring states the rule in force (ANALYSIS_RULES.md).
      additional_variants.py                 Additional variants and unresolved variant identity.
      clinvar_group.py                       ClinVar classification: analysis groups.
      documented_therapy.py                  Documented beta-blocker therapy.
      events.py                              Breakthrough event.
      exclusions.py                          Exclusion codes of the treatment cohort.
      exposure.py                            Peak tail current loss and trafficking loss: model scales.
      first_visit_follow_up.py               USA follow-up from the first specialist visit, whatever the treatment (earlier definition).
      follow_up.py                           End of follow-up and censoring; the USA documented-treatment window.
      genetic_scope.py                       Eligible variants (genetic scope).
      index_event.py                         Events on the day therapy starts (index-event rule).
      qtc.py                                 QTc: source per site and limits.
      record_corrections.py                  Record-level corrections from the private registry.
      site_response.py                       French site response to the variant-identity queries.
      sites.py                               Sites and analysed populations.
      time_zero.py                           Start of follow-up (time zero).
      variant_labels.py                      Assigning variant measurements to patients: label normalisation and documented relabels.
    runtime.py                               Runtime requirements of the steps (the Rscript executable).
    verification.py                          Checks of a run on the study data against the values of the frozen release (private).
tests/
  conftest.py                                Pytest configuration: public tests run in synthetic mode unless a private registry is set.
  fixtures/
    registry.synthetic.yaml                  Invented corrections registry used by synthetic runs (same schema as the private one).
    registry.unit.yaml                       Invented registry entries for the unit tests.
  rule_helpers.py                            Shared helpers of the public rule tests (invented data only).
  test_cohort_combiner.py                    Tests for the cohort combination utilities.
  test_cohort_processors.py                  Tests that the cohort processor templates load and save locally.
  test_data_utils.py                         Tests of the text parsing helpers (ages, numbers, protein labels).
  test_displays.py                           Display items are rendered from the public aggregate release alone (aggregates/), every printed number comes from it, and a value missing from it ...
  test_figure2.py                            Figure 2 is drawn from the aggregate release alone in both styles: QTc per 50 ms (the per-10-ms estimates and ...
  test_private_registry.py                   Loader tests for the private record-level registry (invented records only).
  test_rules_documented_therapy.py           rules/documented_therapy.py: beta-blocker names, treatment courses (invented regimens).
  test_rules_exclusions_clinvar.py           rules/exclusions.py and rules/clinvar_group.py.
  test_rules_exposure.py                     rules/exposure.py: peak tail current and trafficking loss scales.
  test_rules_first_visit_follow_up.py        rules/first_visit_follow_up.py: the earlier USA definition (first visit to last visit, any treatment).
  test_rules_follow_up.py                    rules/follow_up.py: documented-treatment window, censoring at a stop (invented dates and ages).
  test_rules_genetic_scope.py                rules/genetic_scope.py, rules/additional_variants.py, rules/variant_labels.py (invented labels and inventories).
  test_rules_index_event.py                  rules/index_event.py: events on the day therapy starts (invented dates and ages).
  test_rules_qtc.py                          rules/qtc.py: QTc source and limits (invented ECGs).
  test_rules_record_corrections.py           rules/record_corrections.py: guards on registry corrections (invented values).
  test_rules_time_zero_events.py             rules/time_zero.py and rules/events.py.
  test_treatment_cohort_usa.py               dataset/treatment_cohort.usa_rows: USA rows of the treatment cohort (invented records).
tools/
  kcnh2_Q12809_reference.txt                 KCNH2 reference protein sequence (UniProt Q12809).
  leak_allow.txt                             Reviewed exceptions of the leak scan, each with its reason.
  leak_scan.py                               Pre-publication leak scanner: reports anything in a release folder that may disclose patient or private information.
  make_synthetic_data.py                     Make a synthetic input tree for the KCNH2 breakthrough-event pipeline (public; no patient data).
  run_pipeline.py                            Run the analysis pipeline step by step.
```
