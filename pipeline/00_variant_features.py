"""Step 00a: merge the variant-level assay, AlphaMissense and penetrance files into one feature table.

Usage: python pipeline/00_variant_features.py --covariate-path data/raw/features --output data/raw/features/merged_covariates.csv
"""
import sys

from kcnh2_breakthrough.ingest import merge_covariates

if __name__ == "__main__":
    sys.exit(merge_covariates.main())
