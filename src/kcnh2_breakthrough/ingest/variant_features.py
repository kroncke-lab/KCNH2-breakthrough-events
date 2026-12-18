"""Variant-level assay and annotation files: loading, quality control and the 0-4 dysfunction scales."""
from __future__ import annotations

import re
from pathlib import Path
from typing import Optional

import pandas as pd
import numpy as np


# Three-letter to one-letter amino acid code mapping
AA_CODE_MAP = {
    'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C',
    'Gln': 'Q', 'Glu': 'E', 'Gly': 'G', 'His': 'H', 'Ile': 'I',
    'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P',
    'Ser': 'S', 'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V',
    'Ter': '*'  # Stop codon
}


def parse_variant_name(variant_str: str) -> Optional[str]:
    """Parse variant name from different formats to single-letter amino acid code.

    Handles formats:
    - p.Met1Thr -> M1T
    - p.Lys897Thr -> K897T
    - p.Gly187_Gly189del -> G187Del
    - M1T -> M1T (already in correct format)

    Args:
        variant_str: Variant name in various formats

    Returns:
        Variant name in single-letter amino acid code format, or None if parsing fails
    """
    if pd.isna(variant_str):
        return None

    variant_str = str(variant_str).strip()

    # If already in single-letter format (e.g., M1T, K897T), return as-is
    # Pattern: single letter, digits, single letter(s) or "Del"
    if re.match(r'^[A-Z]\d+([A-Z]+|Del|Ins|Dup|fs)$', variant_str):
        return variant_str

    # Handle p.AlaXXXYyy format (three-letter code with p. prefix)
    # Missense: p.Met1Thr -> M1T
    match = re.match(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})', variant_str)
    if match:
        ref_aa, pos, alt_aa = match.groups()
        ref_single = AA_CODE_MAP.get(ref_aa)
        alt_single = AA_CODE_MAP.get(alt_aa)
        if ref_single and alt_single:
            return f"{ref_single}{pos}{alt_single}"

    # Handle deletions: p.Gly187_Gly189del -> G187Del
    match = re.match(r'p\.([A-Z][a-z]{2})(\d+)_[A-Z][a-z]{2}\d+del', variant_str)
    if match:
        ref_aa, pos = match.groups()
        ref_single = AA_CODE_MAP.get(ref_aa)
        if ref_single:
            return f"{ref_single}{pos}Del"

    # Handle single residue deletion: p.Gly187del -> G187Del
    match = re.match(r'p\.([A-Z][a-z]{2})(\d+)del', variant_str)
    if match:
        ref_aa, pos = match.groups()
        ref_single = AA_CODE_MAP.get(ref_aa)
        if ref_single:
            return f"{ref_single}{pos}Del"

    # If no pattern matched, return original
    return variant_str


class CovariateLoader:
    """Load and QC covariate data for KCNH2 variant modeling."""
    
    def __init__(self, base_path: str | Path):
        """Initialize covariate loader.
        
        Args:
            base_path: Base directory containing covariate data files
        """
        self.base_path = Path(base_path)
        self._gnomad: Optional[pd.DataFrame] = None
        self._clinvar: Optional[pd.DataFrame] = None
        self._trafficking: Optional[pd.DataFrame] = None
        self._alphamissense: Optional[pd.DataFrame] = None
        self._peak_tail: Optional[pd.DataFrame] = None
        self._lqt2_penetrance: Optional[pd.DataFrame] = None
    
    def load_gnomad(self, filename: str = "gnomAD_v4.1.0_(non-UKB)_simple.csv") -> pd.DataFrame:
        """Load gnomAD allele frequency data.
        
        Args:
            filename: Name of gnomAD CSV file
            
        Returns:
            DataFrame with columns: var, gnomad.v4
        """
        path = self.base_path / filename
        df = pd.read_csv(path)
        df = df.drop_duplicates()
        self._gnomad = df[['var', 'gnomad.v4']]
        return self._gnomad
    
    def load_clinvar(self, filename: str = "clinvar_result_kcnh2_20240222.csv") -> pd.DataFrame:
        """Load ClinVar pathogenicity annotations.
        
        Args:
            filename: Name of ClinVar CSV file
            
        Returns:
            DataFrame with columns: var, clinvar, clinvar.description
        """
        path = self.base_path / filename
        df = pd.read_csv(path)
        df = df.drop_duplicates()
        self._clinvar = df[['var', 'clinvar', 'clinvar.description']]
        return self._clinvar
    
    def load_trafficking(
        self,
        filename: str = "trafficking-whole-enchilada-clean-raw_2.csv",
        missing_threshold: float = 0.25,
        se_threshold: float = 20.0
    ) -> pd.DataFrame:
        """Load and QC trafficking functional data.

        Quality control steps:
        1. Remove residue positions with >25% missing values (if resnum column exists)
        2. Rescale scores from 0-100 to 0-4 (inverted)
        3. Clip values to [0, 1] range before rescaling
        4. Remove measurements with SE >= 20

        Args:
            filename: Name of trafficking CSV file
            missing_threshold: Maximum proportion of missing values per residue
            se_threshold: Maximum standard error to include

        Returns:
            DataFrame with columns: var, traff_score, score_SE
        """
        path = self.base_path / filename
        df = pd.read_csv(path)

        # Step 1-3: Filter by residue position (only if resnum column exists)
        if 'resnum' in df.columns:
            # Calculate proportion missing per residue position
            traff_grouped = df.groupby('resnum').agg(
                prop_missing=('score', lambda x: x.isna().mean())
            ).reset_index()

            # Filter residues with <25% missing
            resnums_to_keep = traff_grouped[
                traff_grouped['prop_missing'] < missing_threshold
            ]['resnum'].values

            # Filter original data
            df = df[df['resnum'].isin(resnums_to_keep)]
        
        # Select and rename columns
        df = df[['score', 'score_SE', 'var']].copy()
        df.rename(columns={'score': 'traff_score'}, inplace=True)
        
        # Rescale: 0-100 -> 0-1 (inverted) -> 0-4
        df['traff_score'] = df['traff_score'] / 100
        df.loc[df['traff_score'].notna() & (df['traff_score'] < 0), 'traff_score'] = 0
        df.loc[df['traff_score'].notna() & (df['traff_score'] > 1), 'traff_score'] = 1
        
        # Remove high SE measurements
        df = df[df['score_SE'] < se_threshold]
        
        # Invert and scale to 0-4
        df['traff_score'] = (df['traff_score'] * (-1) + 1) * 4
        
        self._trafficking = df
        return self._trafficking
    
    def load_alphamissense(self, filename: str = "Q12809.alpha.missense.txt") -> pd.DataFrame:
        """Load AlphaMissense pathogenicity scores.

        Args:
            filename: Name of AlphaMissense file

        Returns:
            DataFrame with columns: var, am_pathogenicity
        """
        path = self.base_path / filename
        df = pd.read_csv(path, sep="\t")

        cols = df.columns.tolist()

        # Find variant column (look for 'var', 'protein_variant', or use second column)
        var_col = None
        if 'var' in cols:
            var_col = 'var'
        elif 'protein_variant' in cols:
            var_col = 'protein_variant'
        elif len(cols) > 1:
            var_col = cols[1]
        else:
            raise ValueError(f"Cannot identify variant column in {filename}. Columns: {cols}")

        # Find pathogenicity column (look for various possible names)
        path_col = None
        for possible_name in ['am_pathogenicity', 'pathogenicity', 'score']:
            if possible_name in cols:
                path_col = possible_name
                break

        # If not found, use the last column as fallback
        if path_col is None:
            if len(cols) > 0:
                path_col = cols[-1]
            else:
                raise ValueError(f"Cannot identify pathogenicity column in {filename}. Columns: {cols}")

        # Select and rename columns
        df = df[[var_col, path_col]].copy()
        df.rename(columns={var_col: 'var', path_col: 'am_pathogenicity'}, inplace=True)

        self._alphamissense = df
        return self._alphamissense
    
    def load_peak_tail_current(
        self,
        sync_file: str = "533variants_CD.csv",
        sync2_file: str = "peak_tail_50mV.csv",
        sync3_file: str = "gnomAD variants_200123.csv",
        sync4_file: str = "215_KCNH2_variants.xlsx"
    ) -> pd.DataFrame:
        """Load and merge peak tail current measurements from multiple sources.

        Data Sources (in priority order):
        ---------------------------------
        1. 533variants_CD.csv (Primary)
           - 533 variants, scale 0-100 (% WT)
           - Main syncropatch dataset

        2. peak_tail_50mV.csv (Secondary)
           - 458 variants, scale 0-2 (normalized)
           - Multiplied by 100 to match % WT scale

        3. gnomAD variants_200123.csv (Tertiary)
           - 30 variants, scale 0-1.4 (normalized)
           - Multiplied by 100 to match % WT scale

        4. 215_KCNH2_variants.xlsx (Quaternary)
           - 215 variants, uses '% WT' column (0-100 scale)
           - Variant names parsed from 'unique missense indel' column

        Processing Pipeline:
        --------------------
        1. Load all sources, scale secondary/tertiary by x100
        2. Deduplicate with priority: Primary > Secondary > Tertiary > Quaternary
        3. Final scaling:
           - Divide by 100 -> 0-1 range
           - Clip to [0, 1]
           - Invert: (1 - value) so higher = more dysfunction
           - Scale to 0-4: multiply by 4

        Final Output Scale:
        -------------------
        - 0 = 100% of wild-type function (normal)
        - 4 = 0% of wild-type function (complete loss)
        - Each unit represents 25% of functional range

        For Cox models, we report HR per 10% of range (0.4 units).

        Args:
            sync_file: Primary peak tail current file (533variants_CD.csv)
            sync2_file: Secondary peak tail current file (peak_tail_50mV.csv)
            sync3_file: Tertiary peak tail current file (gnomAD variants_200123.csv)
            sync4_file: Quaternary peak tail current file (215_KCNH2_variants.xlsx)

        Returns:
            DataFrame with columns: var, peak_tail (scaled 0-4)
        """
        # Load primary source
        sync = pd.read_csv(self.base_path / sync_file)
        sync = sync[['var', 'peak_tail']]

        # Load secondary source and scale
        sync_2 = pd.read_csv(self.base_path / sync2_file)
        sync_2 = sync_2[['var', 'peak_tail']].copy()
        sync_2['peak_tail'] = sync_2['peak_tail'] * 100

        # Load tertiary source and scale
        sync_3 = pd.read_csv(self.base_path / sync3_file)
        sync_3['peak_tail'] = sync_3['peak_tail'] * 100

        # Load quaternary source (Excel) and scale
        sync_4 = pd.read_excel(self.base_path / sync4_file)

        # Handle different column names in sync_4 file
        # Expected: 'unique missense indel' and '% WT' columns
        if 'unique missense indel' in sync_4.columns:
            # Parse variant names from p.Met1Thr format to M1T format
            sync_4['var'] = sync_4['unique missense indel'].apply(parse_variant_name)

        if '% WT' in sync_4.columns:
            sync_4['peak_tail'] = sync_4['% WT']

        sync_4 = sync_4[['var', 'peak_tail']].copy()   # '% WT' is already on the 0-100 scale

        # Remove duplicates with preference for earlier sources
        sync_names = set(sync['var'].unique())
        sync_2 = sync_2[~sync_2['var'].isin(sync_names)]
        sync_2 = sync_2.drop_duplicates()

        # Merge first two
        merged = pd.concat([sync, sync_2], ignore_index=True)

        # Remove sync_3 duplicates
        sync_names = set(merged['var'].unique())
        sync_3 = sync_3[~sync_3['var'].isin(sync_names)]
        sync_3 = sync_3.drop_duplicates()

        # Merge sync_3
        merged = pd.concat([merged, sync_3], ignore_index=True)

        # Remove sync_4 duplicates
        sync_names = set(merged['var'].unique())
        sync_4 = sync_4[~sync_4['var'].isin(sync_names)]
        sync_4 = sync_4.drop_duplicates()

        # Final merge
        df = pd.concat([merged, sync_4], ignore_index=True)
        
        # Rescale peak tail to 0-4 (inverted)
        df['peak_tail'] = df['peak_tail'] / 100
        df.loc[df['peak_tail'].notna() & (df['peak_tail'] < 0), 'peak_tail'] = 0
        df.loc[df['peak_tail'].notna() & (df['peak_tail'] > 1), 'peak_tail'] = 1
        df.loc[df['peak_tail'].notna(), 'peak_tail'] = (
            df.loc[df['peak_tail'].notna(), 'peak_tail'] * (-1) + 1
        ) * 4
        
        self._peak_tail = df
        return self._peak_tail

    def load_lqt2_penetrance(self, filename: str = "LQT2_Penetrance_Revised.csv") -> pd.DataFrame:
        """Load LQT2 penetrance adjusted values.

        Args:
            filename: Name of LQT2 penetrance CSV file

        Returns:
            DataFrame with columns: var, LQT2_penetrance_adj
        """
        path = self.base_path / filename
        df = pd.read_csv(path)
        df = df.drop_duplicates()
        # Select only var and LQT2_penetrance_adj columns
        self._lqt2_penetrance = df[['var', 'LQT2_penetrance_adj']]
        return self._lqt2_penetrance

    def load_all(
        self,
        gnomad_file: Optional[str] = None,
        clinvar_file: Optional[str] = None,
        trafficking_file: Optional[str] = None,
        alphamissense_file: Optional[str] = None,
        sync_files: Optional[tuple[str, str, str, str]] = None,
        lqt2_penetrance_file: Optional[str] = None
    ) -> dict[str, pd.DataFrame]:
        """Load all covariate datasets.

        Args:
            gnomad_file: Override default gnomAD filename
            clinvar_file: Override default ClinVar filename
            trafficking_file: Override default trafficking filename
            alphamissense_file: Override default AlphaMissense filename
            sync_files: Override default peak tail current filenames (tuple of 4)
            lqt2_penetrance_file: Override default LQT2 penetrance filename

        Returns:
            Dictionary mapping covariate names to DataFrames
        """
        results = {}

        results['gnomad'] = self.load_gnomad(gnomad_file or "gnomAD_v4.1.0_(non-UKB)_simple.csv")
        results['clinvar'] = self.load_clinvar(clinvar_file or "clinvar_result_kcnh2_20240222.csv")
        results['trafficking'] = self.load_trafficking(
            trafficking_file or "trafficking-whole-enchilada-clean-raw_2.csv"
        )
        results['alphamissense'] = self.load_alphamissense(
            alphamissense_file or "Q12809.alpha.missense.txt"
        )

        if sync_files:
            results['peak_tail'] = self.load_peak_tail_current(*sync_files)
        else:
            results['peak_tail'] = self.load_peak_tail_current()

        results['lqt2_penetrance'] = self.load_lqt2_penetrance(
            lqt2_penetrance_file or "LQT2_Penetrance_Revised.csv"
        )

        return results
    
    def merge_covariates(
        self,
        base_df: pd.DataFrame,
        var_col: str = 'var',
        covariates: Optional[list[str]] = None
    ) -> pd.DataFrame:
        """Merge covariate data onto a base DataFrame.
        
        Args:
            base_df: Base DataFrame to merge covariates onto
            var_col: Name of variant column in base_df
            covariates: List of covariates to merge. If None, merges all loaded.
                       Options: 'gnomad', 'clinvar', 'trafficking', 'alphamissense', 'peak_tail'
        
        Returns:
            DataFrame with covariates merged on variant column
        """
        result = base_df.copy()
        
        covariate_map = {
            'gnomad': self._gnomad,
            'clinvar': self._clinvar,
            'trafficking': self._trafficking,
            'alphamissense': self._alphamissense,
            'peak_tail': self._peak_tail,
            'lqt2_penetrance': self._lqt2_penetrance
        }
        
        if covariates is None:
            covariates = [k for k, v in covariate_map.items() if v is not None]
        
        for cov_name in covariates:
            cov_df = covariate_map.get(cov_name)
            if cov_df is None:
                raise ValueError(
                    f"Covariate '{cov_name}' not loaded. Call load_{cov_name}() first."
                )
            result = result.merge(cov_df, left_on=var_col, right_on='var', how='left')
        
        return result
