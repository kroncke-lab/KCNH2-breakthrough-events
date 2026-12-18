#!/usr/bin/env python3
"""
Step 00a: merge the variant-level files into one feature table, keyed by protein variant.

This script loads and merges:
- gnomAD allele frequencies
- ClinVar pathogenicity annotations
- Trafficking scores
- AlphaMissense pathogenicity scores
- Peak tail current (syncropatch) measurements
- LQT2 penetrance adjusted values

All covariates are matched on protein variant name (e.g., A561V) and
output to a single CSV file for review.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

# Add src to path

from kcnh2_breakthrough.ingest.variant_features import CovariateLoader


def main():
    """Step 00a: merge the variant-level files into one feature table (one row per variant)."""
    parser = argparse.ArgumentParser(
        description="Merge all KCNH2 covariates by variant name"
    )
    parser.add_argument(
        "--covariate-path",
        type=str,
        required=True,
        help="Path to directory containing covariate files",
    )
    parser.add_argument(
        "--output",
        type=str,
        default="merged_covariates.csv",
        help="Output CSV file path (default: merged_covariates.csv)",
    )
    parser.add_argument(
        "--gnomad-file",
        type=str,
        default=None,
        help="gnomAD filename (default: gnomAD_v4.1.0_(non-UKB)_simple.csv)",
    )
    parser.add_argument(
        "--clinvar-file",
        type=str,
        default=None,
        help="ClinVar filename (default: clinvar_result_kcnh2_20240222.csv)",
    )
    parser.add_argument(
        "--trafficking-file",
        type=str,
        default=None,
        help="Trafficking filename (default: trafficking-whole-enchilada-clean-raw_2.csv)",
    )
    parser.add_argument(
        "--alphamissense-file",
        type=str,
        default=None,
        help="AlphaMissense filename (default: Q12809.alpha.missense.txt)",
    )
    parser.add_argument(
        "--sync-file",
        type=str,
        default=None,
        help="Primary syncropatch file (default: 533variants_CD.csv)",
    )
    parser.add_argument(
        "--sync2-file",
        type=str,
        default=None,
        help="Secondary syncropatch file (default: peak_tail_50mV.csv)",
    )
    parser.add_argument(
        "--sync3-file",
        type=str,
        default=None,
        help="Tertiary syncropatch file (default: gnomAD variants_200123.csv)",
    )
    parser.add_argument(
        "--sync4-file",
        type=str,
        default=None,
        help="Quaternary syncropatch file (default: 215_KCNH2_variants.xlsx)",
    )
    parser.add_argument(
        "--lqt2-penetrance-file",
        type=str,
        default=None,
        help="LQT2 penetrance file (default: LQT2_Penetrance_Revised.csv)",
    )

    args = parser.parse_args()

    print("=" * 80)
    print("KCNH2 COVARIATE MERGER")
    print("=" * 80)
    print(f"\nCovariate directory: {args.covariate_path}")
    print(f"Output file: {args.output}\n")

    # Initialize loader
    loader = CovariateLoader(args.covariate_path)

    # Prepare file arguments
    sync_files = None
    if args.sync_file or args.sync2_file or args.sync3_file or args.sync4_file:
        sync_files = (
            args.sync_file or "533variants_CD.csv",
            args.sync2_file or "peak_tail_50mV.csv",
            args.sync3_file or "gnomAD variants_200123.csv",
            args.sync4_file or "215_KCNH2_variants.xlsx",
        )

    # Load all covariates
    print("Loading covariates...")
    print("-" * 80)

    try:
        covariates = loader.load_all(
            gnomad_file=args.gnomad_file,
            clinvar_file=args.clinvar_file,
            trafficking_file=args.trafficking_file,
            alphamissense_file=args.alphamissense_file,
            sync_files=sync_files,
            lqt2_penetrance_file=args.lqt2_penetrance_file,
        )
    except Exception as e:
        print(f"\n❌ ERROR loading covariates: {e}")
        print("\nPlease check:")
        print("  1. The covariate path is correct")
        print("  2. All required files exist in the directory")
        print("  3. File names match the defaults or are specified with --*-file arguments")
        return 1

    print("\n✓ Successfully loaded all covariates!\n")

    # Print summary for each covariate
    print("COVARIATE SUMMARIES:")
    print("-" * 80)

    for name, df in covariates.items():
        if df is not None:
            print(f"\n{name.upper()}:")
            print(f"  Shape: {df.shape[0]} variants × {df.shape[1]} columns")
            print(f"  Columns: {', '.join(df.columns.tolist())}")

            # Show first few variants
            if 'var' in df.columns:
                variants = df['var'].head(5).tolist()
                print(f"  Example variants: {', '.join(str(v) for v in variants)}")

    # Merge all covariates using outer join to include all variants
    print("\n" + "=" * 80)
    print("MERGING COVARIATES BY VARIANT NAME")
    print("=" * 80)

    # Start with all unique variants from all sources
    all_variants = set()
    for name, df in covariates.items():
        if df is not None and 'var' in df.columns:
            all_variants.update(df['var'].dropna().unique())

    print(f"\nTotal unique variants across all sources: {len(all_variants)}")

    # Create base DataFrame with all variants
    merged_df = pd.DataFrame({'var': sorted(all_variants)})
    print(f"Starting with {len(merged_df)} unique variants\n")

    # Merge each covariate
    merge_order = ['gnomad', 'clinvar', 'trafficking', 'alphamissense', 'peak_tail', 'lqt2_penetrance']

    for cov_name in merge_order:
        df = covariates.get(cov_name)
        if df is not None and 'var' in df.columns:
            n_before = len(merged_df)
            n_cov_variants = len(df)

            # Perform outer merge to keep all variants
            merged_df = merged_df.merge(df, on='var', how='outer')

            n_after = len(merged_df)
            n_matched = df['var'].isin(merged_df['var']).sum()

            print(f"✓ Merged {cov_name}:")
            print(f"    {n_cov_variants} variants in covariate")
            print(f"    {n_matched} matched with existing data")
            print(f"    {n_after - n_before} new variants added")
            print(f"    Total variants: {n_after}")

    print("\n" + "=" * 80)
    print("MERGED DATASET SUMMARY")
    print("=" * 80)

    print(f"\nFinal shape: {merged_df.shape[0]} variants × {merged_df.shape[1]} columns")
    print(f"\nColumns: {', '.join(merged_df.columns.tolist())}")

    # Missing data summary
    print("\n" + "-" * 80)
    print("MISSING DATA SUMMARY:")
    print("-" * 80)

    for col in merged_df.columns:
        if col != 'var':
            n_missing = merged_df[col].isna().sum()
            n_present = merged_df[col].notna().sum()
            pct_missing = 100 * n_missing / len(merged_df)
            pct_present = 100 * n_present / len(merged_df)
            print(f"\n{col}:")
            print(f"  Present: {n_present}/{len(merged_df)} ({pct_present:.1f}%)")
            print(f"  Missing: {n_missing}/{len(merged_df)} ({pct_missing:.1f}%)")

    # Show variants with complete data
    print("\n" + "-" * 80)
    print("COMPLETENESS ANALYSIS:")
    print("-" * 80)

    # Count how many covariates each variant has
    covariate_cols = [col for col in merged_df.columns if col != 'var']
    merged_df['n_covariates'] = merged_df[covariate_cols].notna().sum(axis=1)

    for n in range(len(covariate_cols), -1, -1):
        count = (merged_df['n_covariates'] == n).sum()
        if count > 0:
            pct = 100 * count / len(merged_df)
            print(f"  {n}/{len(covariate_cols)} covariates: {count} variants ({pct:.1f}%)")

    # Show example variants with all covariates
    complete_variants = merged_df[merged_df['n_covariates'] == len(covariate_cols)]
    if len(complete_variants) > 0:
        print(f"\n✓ {len(complete_variants)} variants have all {len(covariate_cols)} covariates!")
        print("\nExample variants with complete data:")
        display_cols = ['var'] + covariate_cols[:6]  # Show first 6 columns
        print(complete_variants[display_cols].head(10).to_string(index=False))

    # Drop the helper column
    merged_df = merged_df.drop(columns=['n_covariates'])

    # Save to CSV
    print("\n" + "=" * 80)
    print("SAVING OUTPUT")
    print("=" * 80)

    merged_df.to_csv(args.output, index=False)
    print(f"\n✓ Merged covariates saved to: {args.output}")
    print(f"  {len(merged_df)} variants × {len(merged_df.columns)} columns")

    # Show preview of output
    print("\n" + "-" * 80)
    print("PREVIEW OF OUTPUT FILE (first 20 rows):")
    print("-" * 80)
    print(merged_df.head(20).to_string(index=False))

    print("\n" + "=" * 80)
    print("✓ SUCCESS! All covariates merged and saved.")
    print("=" * 80)

    return 0


if __name__ == "__main__":
    sys.exit(main())
