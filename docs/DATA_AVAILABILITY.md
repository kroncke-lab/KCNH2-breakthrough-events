# Data availability

## Statement for the article

The analysis code, synthetic data with the structure of the clinical source files, the aggregate values underlying
every figure and table, and the frozen snapshot of public ClinVar records used for variant classification are
available at https://github.com/kroncke-lab/KCNH2-breakthrough-events and archived at [TBD: archive DOI]. Patient-level clinical data are held by the
four contributing sites (Bichat Hospital, Paris; Istituto Auxologico Italiano, Milan; National Cerebral and
Cardiovascular Center, Suita, and Shiga University of Medical Science, Otsu; Mayo Clinic, Rochester) and cannot be
shared publicly under the ethics approvals and data-use agreements that govern them. Qualified researchers may request
access through the corresponding author; access requires approval by each contributing site and a data-use agreement.

## What is shared

- The code that builds the analysis dataset, fits the models and draws the figures and tables (MIT licence).
- A generator of synthetic site files, and the synthetic files and synthetic corrections registry it writes. They have
  the layout of the clinical files and contain no clinical record (CC BY 4.0).
- The aggregate values behind every figure and table: model estimates and confidence intervals, interaction tests,
  discrimination results, cohort flow counts, Kaplan-Meier summaries, imputation summaries and the printed table
  values (CC BY 4.0). Kaplan-Meier curves are released as values on a fixed grid of 1/20 year, not as step times;
  exact event times appear only where the article prints them (events that fall exactly at 10 or 15 years, which
  the Kaplan-Meier legends name).
- The snapshot of public ClinVar records for KCNH2 retrieved in October 2026 and used for all ClinVar analyses:
  `reference/clinvar_kcnh2_20261015.json.gz` (SHA-256 `3befff9e05fa22580fd004e6a0241601da781c292bda12c6245dd3795bc8a610`).
- [TBD: per-variant peak tail current and trafficking values, if their release is agreed with the assay
  laboratories.]

## What is not shared, and why

- Patient-level clinical data, including dates, ages, events, QTc values and variant assignments of individual
  patients. They are held by the contributing sites under their ethics approvals and data-use agreements.
- The corrections registry, which lists record-level corrections and exclusions by site record. It refers to
  individual patients. The public code reports these corrections only as counts by category and site.
- The input configuration, which gives the locations and checksums of the site files.
- The per-variant LQT2 penetrance estimates and their parameters. They were estimated in part from carriers in these
  cohorts, and for rare variants they could reveal the number of affected and unaffected carriers in one family. They
  are not used by the analysis.

## How to request access

Send requests to the corresponding author (Brett M. Kroncke, Vanderbilt University Medical Center; contact details in the article). A request should state the research
question, the analysis plan, the data elements needed and the requesting institution's ethics approval. Each
contributing site decides on access to its own data under its approvals and local regulations. Data are released only
under a data-use agreement with each site that agrees. [TBD: expected response time and any conditions set by the
sites.]
