# Peak tail current and breakthrough cardiac events in KCNH2 carriers

Analysis code for Brett M. Kroncke et al., "Peak tail current predicts breakthrough events in beta-blocker-treated LQT2 patients" (manuscript in preparation; publication details and DOI [TBD]).

Entries marked [TBD] are placeholders until the article details and the remaining release decisions are final.

## The study

We asked whether loss of peak tail current, measured for each KCNH2 missense variant by automated patch clamp,
predicts a first breakthrough cardiac event during documented beta-blocker therapy, beyond sex and QTc. Patients came
from four sites: Bichat Hospital, Paris (France); Istituto Auxologico Italiano, Milan (Italy); the National Cerebral
and Cardiovascular Center, Suita, and Shiga University of Medical Science, Otsu (Japan); and Mayo Clinic, Rochester,
Minnesota (USA). The primary model is a Cox model of time to the first event with sex, QTc and peak tail current loss
per 10 percentage points. In the primary cohort of 440 patients with 51 events, the hazard ratio for peak tail current
loss was 1.45 (95% CI 1.17-1.80).

The rules of the analysis are stated in `ANALYSIS_RULES.md` and their history in `CHANGELOG.md`. Input files and
columns are described in `docs/DATA_DICTIONARY.md`. This repository corresponds to analysis release 2.13.

## What is in the repository

- The code that builds the analysis dataset from the site files, fits the models, runs the resampling and imputation,
  and draws the figures: the package `src/kcnh2_breakthrough/` (`ingest`, `harmonise`, `rules`, `dataset`, `models`,
  `figures`), one numbered entry point per step in `pipeline/`, and the runner `tools/run_pipeline.py` with a `Makefile`.
  The analysis constants (scales, QTc limits, seeds, numbers of draws and imputations, tolerances) are in
  `config/analysis.yaml`, each with its unit and reason. `TREE.md` lists every file.
- The R code that refits the reported models independently: `r/fit_documented_prescription.R` (steps 05 and 09a),
  `r/figure_values.R` (step 11) and `r/verify_models.R` (step 11b, every displayed model).
- A generator of synthetic site files with the same layout as the clinical files, and a synthetic corrections
  registry with the same schema as the private one (`tools/make_synthetic_data.py`,
  `tests/fixtures/registry.synthetic.yaml`, `config/inputs.synthetic.yaml`).
- The aggregate values behind every figure and table of the article, in `aggregates/` (written by steps 11b and 12;
  see "Redrawing the figures and tables from the aggregate values").
- The frozen snapshot of the public ClinVar records for KCNH2 retrieved in October 2026 and used for every ClinVar
  analysis: `reference/clinvar_kcnh2_20261015.json.gz` (input key `clinvar_snapshot`; SHA-256
  `3befff9e05fa22580fd004e6a0241601da781c292bda12c6245dd3795bc8a610`). `pipeline/00_fetch_clinvar.py` fetches a new,
  dated snapshot; the analysis never refreshes it.
- Environment files (`environment.yml`, `requirements-lock.txt`, `Dockerfile`) and tests that run on synthetic data.
- [TBD: variant-level peak tail current and trafficking values, if their release is agreed with the assay
  laboratories.]

## What is not in the repository

- Patient-level clinical data. They are held by the four sites and cannot be shared publicly; see
  `docs/DATA_AVAILABILITY.md`.
- The private corrections registry. It lists record-level corrections and exclusions, such as date-entry fixes,
  start ages written as text, duplicate records and site answers on variant identity. The code reads it from a private
  file and reports only counts by category.
- The private input configuration, which gives the location and SHA-256 checksum of each site file
  (`config/inputs.example.yaml` lists every input key with placeholder paths).
- The variant-level LQT2 penetrance estimates. They were derived in part from carriers in these cohorts and are not
  used by the analysis.
- The manuscript and its working files.

## Reproducing the figures online

[![Reproduce figures](https://github.com/kroncke-lab/KCNH2-breakthrough-events/actions/workflows/reproduce.yml/badge.svg)](https://github.com/kroncke-lab/KCNH2-breakthrough-events/actions/workflows/reproduce.yml)

The workflow `.github/workflows/reproduce.yml` redraws every figure and table of the article on GitHub's machines
after each change to the repository. Each run keeps two downloadable results (a GitHub sign-in is needed):
`displays-from-aggregates`, with every figure as PNG and PDF, the table values, the legends, a review PDF and
`numbers_check.md`, which gives the source of every printed number; and `displays-from-synthetic-data`, from the whole
pipeline, R refits included, run on synthetic data. The displays of the archived release are attached to [TBD: release
tag and DOI]. To work in a browser, open a codespace (Code, then Codespaces) and run `make figures`. Neither route reads
patient-level data.

## Quick start on synthetic data

The synthetic files are random. They have the layout of the clinical files and a built-in association between
current loss and events, so every step runs and the figures resemble the published ones. Their numbers are not study
results.

```bash
git clone https://github.com/kroncke-lab/KCNH2-breakthrough-events.git
cd KCNH2-breakthrough-events
conda env create -f environment.yml
conda activate kcnh2-breakthrough
Rscript -e 'install.packages("https://cloud.r-project.org/src/contrib/Archive/survival/survival_3.6-4.tar.gz", repos = NULL, type = "source")'
pip install --no-deps -r requirements-lock.txt
pip install --no-deps -e .
make synthetic        # writes the synthetic inputs, runs every step, writes results under synthetic_run/
make check            # unit tests on synthetic fixtures and the leak scan of the committed files
```

With Docker:

```bash
docker build -t kcnh2-breakthrough .
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD":/work kcnh2-breakthrough make synthetic
```

A full synthetic run takes about 6 minutes on four cores; most of the time is spent on bootstrap resampling. A run
that is interrupted continues where it stopped when the same command is given again; a single synthetic step runs
with `python tools/run_pipeline.py run --synthetic --work synthetic_run --steps 09d` (without `--synthetic` the
runner reads the private clinical inputs). `python tools/run_pipeline.py list` shows the steps and the display items
each one feeds. The synthetic aggregate release is written to
`synthetic_run/results/documented_treatment_v2.13/public_aggregates/` and its display items to
`synthetic_run/results/documented_treatment_v2.13/displays/`.

## Redrawing the figures and tables from the aggregate values

Every number drawn or printed in the tables, figures, legends and table notes of the article is in the aggregate
release in `aggregates/` (`MANIFEST.json` gives the SHA-256 and a one-line description of each file):

| File | Content |
| --- | --- |
| `display_values.json` | every printed number, every term of every displayed Cox model, tests, C-indices, descriptive statistics, cohort flow, Kaplan-Meier risks and numbers at risk at the printed times, counts quoted in legends |
| `km_curves_grid.csv` | Kaplan-Meier curves of Figures 1, S2 and S5 on a fixed grid of 1/20 year (about 18 days) from 0 to 15 years |
| `model_terms.csv` | every term of every displayed Cox model (lifelines) |
| `r_verification.csv` | the same models refitted in R survival, term by term, with the differences |

The renderers read only these files, check their hashes and fit no model; a value missing from the release stops the
rendering with its key. Each run also writes `numbers_check.md`, which lists every printed number with the key it
was read from.

```bash
make figures                         # figures, legends.json, tables.json, numbers_check.md -> results/displays/
make displays                        # the same and the review PDF (KCNH2_display_items.pdf) and legends.md
make displays AGGREGATES=<folder>    # from another aggregate release (for example one written by make synthetic)
```

The Kaplan-Meier curves are drawn from the grid file: at the printed width a step moves by at most 0.4 mm, less than
the drawn line, while no event or censoring day can be read from the file. Values printed at 0, 5, 10 and 15 years are
exact. Exact event times appear in the release only where the article prints them: the events that fall exactly at 10
or 15 years, which the Kaplan-Meier legends name (`kaplan_meier.<grouping>.groups.<third>.events_exactly_at`). Figures
are drawn with the Liberation Sans 2.1.5 files in `fonts/` (SIL Open Font License, `fonts/OFL.txt`), so every machine
uses the same font files; their SHA-256 checksums are recorded in `figure_qa.json`.

## Running the full pipeline on the clinical data (study team)

Place the site files and the private corrections registry where the private input configuration expects them
(`config/inputs.yaml`, or the file named by `KCNH2_INPUTS`; the registry is `data/private/registry.yaml`, or the
file named by `KCNH2_REGISTRY`; `config/inputs.example.yaml` lists the keys). Every site file is checked against its pinned SHA-256 checksum
before use, and a run stops if a file differs or a private file is missing. Then run:

```bash
make all      # variant features, ingest, harmonise, build dataset, fit models, resample, figure data, render
make verify   # compares the new run with the frozen release 2.13 (private golden checks in tests/private/)
```

R is required on this route: the R refits of the reported models and some of the bootstrap procedures run in R. A run
on the clinical data reproduces the numbers of release 2.13 within the tolerances stated in
`config/analysis.yaml`.

## Display items

In the order of the article. Keys refer to `display_values.json` of the aggregate release. All items are produced by
`make displays` (from the release) and by step 12 of `make all` (which first writes the release from step 11b).

| Item | Content | Values used | Output (`results/displays/`) | Computed in (step: module.function) |
| --- | --- | --- | --- | --- |
| Table 1 | Characteristics of the primary analysis cohort, by site | `tables.table1` | `tables.json`, review PDF | 11b `models/display_values.table1` |
| Table 2 | Models with and without peak tail current loss; C-index and its gain | `models.primary_base`, `models.primary`, `discrimination.primary`, `tests.primary_lr` | `tables.json`, review PDF | 11b `display_values.fit_models`, `lr_test`; C-index bootstrap: 11, `r/figure_values.R` |
| Figure 1 | Cumulative probability of a first event by thirds of peak tail current loss, primary cohort | `kaplan_meier.tertile_primary`; grid `tertile_primary` | `png/Figure1.png`, `pdf/Figure1.pdf` | 11 `models/documented_treatment.stage_km`; 11b `display_values.kaplan_meier` (grid) |
| Figure 2 | Multivariable models without and with peak tail current loss (QTc drawn per 50 ms; asterisk where the 95% CI excludes 1) | `models.multivariable_without`, `models.multivariable_with`, `tests.multivariable_lr`, `multivariable` | `png/Figure2.png`, `pdf/Figure2.pdf` | 11b `display_values.fit_models` (`multivariable_*` in `models/specifications.py`) |
| Figure 3 | Hazard ratio by site and for all sites; site interaction (likelihood ratio, site as covariate; site-stratified test as sensitivity) | `fits`, `interaction` | `png/Figure3.png`, `pdf/Figure3.pdf` | 11 `models/figure_values.estimates`; refitted in 11b (`site_*`, `interaction_*`) |
| Figure S1 | Selection from the site registries to the primary cohort | `flow`, `legend_counts.japan` | `png/FigureS1.png`, `pdf/FigureS1.pdf` | 11 `figure_values.main` (flow) from the inventory of 09a (`dataset/registry.py`) and 10 |
| Table S1 | Patients by event status, and patients not in the primary analysis | `tables.table_s1` | `tables.json`, review PDF | 11b `display_values.table_s1` |
| Figure S2 | As Figure 1, all patients followed during treatment | `kaplan_meier.tertile`; grid `tertile` | `png/FigureS2.png`, `pdf/FigureS2.pdf` | as Figure 1 |
| Table S2 | ClinVar classifications in the primary cohort | `tables.table_s2` | `tables.json`, review PDF | 11b `display_values.table_s2` |
| Figure S3 | Peak tail current and trafficking in the same patients | `fits.current_joint`, `fits.trafficking_joint`, `assays` | `png/FigureS3.png`, `pdf/FigureS3.pdf` | 11 `figure_values.estimates`; bootstrap `models/documented_treatment_resampling.stage_bootstrap` |
| Table S3 | Discrimination at held-out sites | `tables.table_s3` | `tables.json`, review PDF | 11 `figure_values.heldout_sites_fixed`; refitted interval `r/figure_values.R` |
| Figure S4 | Sensitivity analyses | `fits`, `legend_counts.imputation`, `legend_counts.specialist_extra_france` | `png/FigureS4.png`, `pdf/FigureS4.pdf` | 11 `figure_values.estimates`; imputation `documented_treatment_resampling.stage_imputation` |
| Figure S5 | Exploratory: Kaplan-Meier by thirds in patients with QTc of 500 ms or less; QTc < 480 ms, threshold sweep from 450 to 520 ms and interaction tests in the legend | `kaplan_meier.qtc_subgroup`, `qtc_subgroups`; grid `qtc_subgroup` | `png/FigureS5.png`, `pdf/FigureS5.pdf` | 11b `display_values.km_by_thirds`, `qtc_subgroups` |

Figure 2 is drawn as circulated to the authors: no number columns, QTc per 50 ms and an asterisk on each term whose
model-based 95% CI excludes 1 (Wald P < 0.05). The release keeps QTc per 10 ms; the renderer raises that hazard
ratio and its limits to the fifth power (exp(5 x coef), exp(5 x (coef -/+ 1.96 x se))), and `numbers_check.md`
lists both. `KCNH2_FIGURE2_STYLE=numbers make figures` draws the earlier design, with HR (95% CI) columns and QTc
per 10 ms.

The values are computed by step 11 (`figure_values.json`: estimates, resampling, imputation) and step 11b
(`pipeline/11_display_values.py`: every displayed model as data in `models/specifications.py`, all terms, descriptive
tables and legend counts). Step 11b refits every displayed Cox model in R (`r/verify_models.R`) and stops if any term
differs beyond the tolerances in `config/analysis.yaml`; the comparison is `r_verification.csv`. Step 11b does not
repeat the resampling. The Rubin-pooled imputation estimates and the bootstrap intervals are computed once, in step 11,
and are not recomputed in the other language: in R (`r/figure_values.R`) for the C-index gain of Table 2 with its
optimism correction and for the refitted interval of Table S3; in Python for Figure S3 and the fixed-model interval of
Table S3.

Every item starts from the analysis dataset of step 10 (`results/documented_treatment_v2.13/combined_analysis.csv`).
Step 10 keeps the France, Italy and USA rows of release 2.12 and rebuilds the Japanese rows from the second Japanese
return. The release 2.12 rows are built by step 09a (`models/site_response_rerun.prepare`, which applies
`dataset/first_visit_cohort.build_inputs` and `dataset/documented_prescription.derive_prescription_windows` to the
outputs of steps 00a-03 and stops if the clinical fields differ from the release 2.11 file of step 06) and written by
step 09b. Steps 00d, 07, 08 and 09c-09i feed no display item. Step 10 processes the second Japanese return itself
(step 00d writes the same table); the others rebuild results of releases 2.11 and 2.12: the severe-event analysis (not
shown at release 2.13), and the Kaplan-Meier tables, imputation, bootstraps, pore term and held-out sites of release
2.12, which step 11 recomputes for release 2.13. A synthetic run without their outputs writes the same aggregate
release. `make all` and `make synthetic` still run them, so that a run reproduces the change log.

To add a display item: a model specification, its value in step 11b, a renderer in `figures/display_figures.py` or
`display_tables.py`, and an entry in `figures/displays.py` (DISPLAY_ORDER).

## Software requirements

- Python 3.12. Direct dependencies are pinned in `requirements-lock.txt`, among them lifelines 0.30.3, pandas 2.3.3,
  numpy 2.5.4, scipy 1.18.1, matplotlib 3.11.2 and openpyxl 3.1.5.
- R 4.4.1 with the survival package, version 3.6-4.
- A UTF-8 locale. Some column headers in the site files are not ASCII.
- reportlab for the review PDF. The figure font is in `fonts/`; the figures and the review PDF use those files.

The values in `aggregates/` were computed on the clinical data with Python 3.10.12, numpy 2.2.6, pandas 2.3.3, scipy
1.15.3, lifelines 0.30.0, matplotlib 3.10.9, R 4.4.1 and survival 3.6-4 (`aggregates/MANIFEST.json`, key
`software`). The pinned set above runs every step of `make synthetic` and every test of `make check`; a rerun on the
clinical data under it is compared with the release at the tolerances in `config/analysis.yaml`.

Random seeds are fixed in the code. Results are identical between runs on the same machine. Across operating systems
the last decimal places of some estimates may differ, so a check of a new run compares numbers at a stated tolerance
rather than file checksums.

## Data availability

Patient-level data cannot be shared publicly because of the ethics approvals and data agreements of the
participating sites. Qualified researchers may request access as described in `docs/DATA_AVAILABILITY.md`. The code, the
synthetic data and the aggregate values are in this repository [TBD: archive DOI].

## Reporting a problem

Please open an issue at https://github.com/kroncke-lab/KCNH2-breakthrough-events/issues. Give the command you ran, the step that stopped (the runner
prints it), the last lines of its log (`logs/<step>.log`) and your operating system. Only send logs from synthetic
runs: logs of runs on the clinical data can contain patient-level values and must stay with the study team.

## Contact

Brett M. Kroncke, Vanderbilt University Medical Center (see article correspondence upon publication). Please report problems with the code at
https://github.com/kroncke-lab/KCNH2-breakthrough-events/issues.

## Licence

Code: MIT licence (`LICENSE`). Aggregate values and synthetic data: Creative Commons Attribution 4.0 (CC BY 4.0).
Third-party data keep their own terms: the ClinVar records are public data from the US National Center for
Biotechnology Information; AlphaMissense scores are subject to their own licence [TBD: redistributed or fetched by
script].

## How to cite

Please cite the article and this repository. Citation details are in `CITATION.cff` [TBD: archive DOI of this
release].
