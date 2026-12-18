"""Step 09g: discrimination at each held-out site, release 2.12 (no display item).

Table S3 of release 2.13 comes from step 11 (`models/figure_values.heldout_sites_fixed` and `r/figure_values.R`).

Usage: python pipeline/09_heldout_sites.py --version 2.12 --results results/documented_treatment_v2.12
"""
from kcnh2_breakthrough.models import heldout_sites

if __name__ == "__main__":
    heldout_sites.main()
