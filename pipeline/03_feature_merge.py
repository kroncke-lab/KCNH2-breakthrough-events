"""Step 03: merge variant features into the release 2.2 cohort (only merged_survival_data_cleaned.csv is used later).

Usage: python pipeline/03_feature_merge.py --covariates data/raw/features/merged_covariates.csv --cohort <v2.2 cohort CSV> --output-dir <folder>
"""
import sys

from kcnh2_breakthrough.dataset import feature_merge_legacy

if __name__ == "__main__":
    sys.exit(feature_merge_legacy.main())
