#!/usr/bin/env python3
"""Step 03: join the variant features to the release 2.2 cohort.

Only merged_survival_data_cleaned.csv is read by later steps. The step also writes the exploratory survival outputs
of the first analysis release (Cox and Kaplan-Meier summaries and plots) in its output folder; they are kept so that
the step reproduces the frozen release. Event coding: first event per patient, 1 = event, 0 = censored; QTc per 10 ms
(ANALYSIS_RULES.md, QTc, Peak tail current loss).
"""

import argparse
import sys
import warnings
from pathlib import Path
from typing import Optional, Dict, List, Sequence, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from kcnh2_breakthrough.config import (
    MAX_PLAUSIBLE_FOLLOWUP_YEARS, QTC_IMPLAUSIBLE_ABOVE_MS, QTC_MAX_MS, QTC_MIN_MS, SEED_FEATURE_MERGE_LEGACY
)
from kcnh2_breakthrough.rules import qtc as qtc_rules
from kcnh2_breakthrough.rules.exposure import current_loss_per_10pct, loss_percent, per_model_unit, trafficking_loss_per_10pct
from kcnh2_breakthrough.rules.follow_up import implausible_duration
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.utils import concordance_index
from lifelines.plotting import add_at_risk_counts
from lifelines.statistics import proportional_hazard_test
from scipy import stats

# For Royston-Parmar model
try:
    from lifelines import CRCSplineFitter
    ROYSTON_PARMAR_AVAILABLE = True
except ImportError:
    ROYSTON_PARMAR_AVAILABLE = False
    warnings.warn("CRCSplineFitter not available. Using CoxPH only.")

# Set plotting style
sns.set_style("whitegrid")
plt.rcParams['figure.figsize'] = (12, 8)
plt.rcParams['font.size'] = 10

# Set random seed for reproducibility
np.random.seed(SEED_FEATURE_MERGE_LEGACY)


COVARIATE_LABELS = {
    'sex_numeric': 'Male sex',
    'qtc_per_10ms': 'QTc per 10 ms',
    'peak_tail': 'Peak-tail dysfunction per 10% range',
    'traff_score': 'Trafficking dysfunction per 10% range',
    'LQT2_penetrance_adj': 'Bayesian LQT2 penetrance per 10 pp',
}


def label_covariate(name: str) -> str:
    """Return a publication-readable label for a model covariate."""
    if pd.isna(name):
        return ""
    return COVARIATE_LABELS.get(str(name), str(name))


def format_p_value(p_value: float) -> str:
    """Format p-values for plot annotations and summaries."""
    if pd.isna(p_value):
        return "NA"
    if p_value < 0.001:
        return "<0.001"
    return f"{p_value:.3f}"


def format_p_label(p_value: float) -> str:
    """Format a complete p-value label without awkward strings like p=<0.001."""
    formatted = format_p_value(p_value)
    if formatted.startswith("<"):
        return f"p{formatted}"
    return f"p={formatted}"


def likelihood_ratio_test(full_model: CoxPHFitter, reduced_model: CoxPHFitter, df: int = 1) -> Tuple[float, float]:
    """Return nested-model likelihood-ratio chi-square and p-value."""
    lr_stat = 2 * (full_model.log_likelihood_ - reduced_model.log_likelihood_)
    lr_stat = max(float(lr_stat), 0.0)
    return lr_stat, float(stats.chi2.sf(lr_stat, df))



# Corrected in the v2 audit. The previous inline mapper recognised only yes/no/proband/family
# and silently dropped 346 of 1,075 labelled carriers: Italy codes P/F (164), the USA uses
# "Related to an affected family member" (180), and two Japanese records use full-width
# characters. The loss was asymmetric -- 24% of probands but 79% of non-probands -- so any
# proband comparison was built on a differentially truncated cohort.
_PROBAND_LABELS = {"yes", "y", "1", "true", "proband", "p"}
_NON_PROBAND_LABELS = {
    "no", "n", "0", "false", "family", "family member", "f",
    "related to an affected family member",
}


def normalise_proband_label(value):
    """Map the cohort-specific proband codings onto 'Proband' / 'Non-proband' / NA."""
    import unicodedata

    if value is None or (isinstance(value, float) and np.isnan(value)) or value is pd.NA:
        return pd.NA
    text = unicodedata.normalize("NFKC", str(value)).strip().lower()
    if text in _PROBAND_LABELS:
        return "Proband"
    if text in _NON_PROBAND_LABELS:
        return "Non-proband"
    return pd.NA


class EventCounter:
    """Helper class to track and validate event counts across analyses."""

    def __init__(self):
        self.global_n = 0
        self.global_events = 0
        self.stratum_counts = {}

    def set_global(self, n: int, events: int):
        """Set global cohort counts."""
        self.global_n = n
        self.global_events = events

    def add_stratum(self, analysis_name: str, stratum_name: str, n: int, events: int):
        """Add stratum counts."""
        if analysis_name not in self.stratum_counts:
            self.stratum_counts[analysis_name] = {}
        self.stratum_counts[analysis_name][stratum_name] = {'n': n, 'events': events}

    def validate_stratum(self, analysis_name: str) -> bool:
        """Validate that stratum event totals don't exceed global total."""
        if analysis_name not in self.stratum_counts:
            return True

        total_events = sum(s['events'] for s in self.stratum_counts[analysis_name].values())

        # Allow for some patients with missing data in categorical analyses
        if total_events > self.global_events:
            print(f"\n❌ ERROR: Event count validation failed for {analysis_name}")
            print(f"   Global events: {self.global_events}")
            print(f"   Sum across strata: {total_events}")
            print(f"   Stratum breakdown:")
            for stratum, counts in self.stratum_counts[analysis_name].items():
                print(f"      {stratum}: n={counts['n']}, events={counts['events']}")
            return False
        return True

    def to_dataframe(self) -> pd.DataFrame:
        """Convert counts to DataFrame."""
        rows = []
        rows.append({
            'Analysis': 'Global',
            'Stratum': 'All',
            'N': self.global_n,
            'Events': self.global_events,
            'Event_Rate_%': f"{100*self.global_events/self.global_n:.1f}" if self.global_n > 0 else "N/A"
        })

        for analysis, strata in self.stratum_counts.items():
            for stratum, counts in strata.items():
                rows.append({
                    'Analysis': analysis,
                    'Stratum': stratum,
                    'N': counts['n'],
                    'Events': counts['events'],
                    'Event_Rate_%': f"{100*counts['events']/counts['n']:.1f}" if counts['n'] > 0 else "N/A"
                })

        return pd.DataFrame(rows)


def code_sex_numeric(value) -> float:
    """Return 1 for male, 0 for female, and NaN for unknown encodings."""
    if pd.isna(value):
        return np.nan
    text = str(value).strip()
    if not text:
        return np.nan
    numeric = pd.to_numeric(pd.Series([text]), errors="coerce").iloc[0]
    if pd.notna(numeric):
        if numeric == 1:
            return 1.0
        if numeric == 0:
            return 0.0
        return np.nan
    lowered = text.lower()
    if lowered in {"m", "male", "man"}:
        return 1.0
    if lowered in {"f", "female", "woman"}:
        return 0.0
    return np.nan


def format_legend_label(name: str, n: int, events: int) -> str:
    """Format consistent legend labels with n and events."""
    return f"{name} (n={n}, events={events})"


def prepare_km_data(
    df: pd.DataFrame,
    covariate_col: str,
    bins: Optional[Dict] = None,
    category_col_name: str = 'category'
) -> pd.DataFrame:
    """
    Generic helper function to prepare data for Kaplan-Meier analysis.

    This function:
    1. Starts from cleaned dataset with event and duration already defined
    2. Optionally bins the covariate (for QTc, peak-tail dysfunction, etc.)
    3. NEVER touches event or duration columns
    4. Only drops rows where duration, event, or covariate is missing
    5. Prints comprehensive diagnostics

    Parameters
    ----------
    df : pd.DataFrame
        Cleaned dataset with 'had_event_on_bblockers' and 'duration_bblock_to_event_censoring'
    covariate_col : str
        Name of covariate column to analyze (e.g., 'qtc_original_ms', 'peak_tail', 'proband')
    bins : Optional[Dict]
        Dictionary with 'bins' and 'labels' keys for pd.cut(). If None, no binning is performed.
        Example: {'bins': [0, 480, 500, float('inf')], 'labels': ['<480', '480-500', '>500']}
    category_col_name : str
        Name for the category column if binning is performed

    Returns
    -------
    pd.DataFrame
        Filtered dataset ready for KM analysis with optional category column
    """
    print(f"\n{'=' * 80}")
    print(f"PREPARING KM DATA FOR: {covariate_col}")
    print("=" * 80)

    # Required columns
    required_cols = ['duration_bblock_to_event_censoring', 'had_event_on_bblockers', covariate_col]

    # Check if all required columns exist
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        raise ValueError(f"Missing required columns: {missing_cols}")

    # Starting counts
    print(f"\n📊 Starting data:")
    print(f"   Total rows passed in: {len(df)}")
    print(f"   Total events in input: {df['had_event_on_bblockers'].sum()}")

    # Make a copy with only required columns
    km_data = df[required_cols].copy()

    # Drop rows where any required column is missing
    print(f"\n🔍 Checking for missing data:")
    for col in required_cols:
        n_missing = km_data[col].isna().sum()
        if n_missing > 0:
            print(f"   {col}: {n_missing} missing")

    km_data = km_data.dropna(subset=required_cols)
    print(f"   ✓ After dropping missing: {len(km_data)} rows")

    # Drop rows with invalid duration (≤ 0)
    invalid_duration = km_data['duration_bblock_to_event_censoring'] <= 0
    n_invalid = invalid_duration.sum()
    if n_invalid > 0:
        print(f"\n⚠️  Found {n_invalid} rows with duration ≤ 0")
        km_data = km_data[~invalid_duration].copy()
        print(f"   ✓ After removing invalid durations: {len(km_data)} rows")

    # CRITICAL: Verify event counts
    total_events = int(km_data['had_event_on_bblockers'].sum())
    total_censored = int((km_data['had_event_on_bblockers'] == 0).sum())

    print(f"\n📊 Final dataset for KM analysis:")
    print(f"   Total rows kept: {len(km_data)}")
    print(f"   Total events in this subset: {total_events} ({100*total_events/len(km_data):.1f}%)")
    print(f"   Total censored in this subset: {total_censored} ({100*total_censored/len(km_data):.1f}%)")

    # Note: Event count validation removed - dataset size varies

    # Optionally create categories by binning
    if bins is not None:
        print(f"\n🔧 Creating categories for {covariate_col}:")
        print(f"   Bins: {bins.get('bins', 'N/A')}")
        print(f"   Labels: {bins.get('labels', 'N/A')}")

        km_data[category_col_name] = pd.cut(
            km_data[covariate_col],
            bins=bins['bins'],
            labels=bins['labels'],
            right=bins.get('right', False),
            include_lowest=bins.get('include_lowest', True)
        )

        print(f"\n   Category distribution:")
        for cat in km_data[category_col_name].value_counts().sort_index().items():
            cat_events = km_data[km_data[category_col_name] == cat[0]]['had_event_on_bblockers'].sum()
            print(f"      {cat[0]}: n={cat[1]}, events={cat_events}")

    print("=" * 80)

    return km_data


def load_and_merge_data(
    covariates_path: Path,
    cohort_path: Path,
    output_dir: Path,
    event_counter: EventCounter,
    save_cleaned: bool = True,
) -> pd.DataFrame:
    """
    Load and merge covariate and cohort data with proper data cleaning.

    Critical fixes:
    1. Keep only first event per patient
    2. Remove events at time=0 (pre-treatment)
    3. Code QTc per 10ms (not per 50ms)
    4. Code sex as 0=female, 1=male
    5. Verify censoring indicator
    """
    print("=" * 80)
    print("LOADING AND CLEANING DATA")
    print("=" * 80)

    # Load covariates
    print(f"\n📂 Loading covariates from: {covariates_path}")
    covariates = pd.read_csv(covariates_path)
    print(f"   ✓ Loaded {len(covariates)} variants")
    if 'var' in covariates.columns:
        n_before = len(covariates)
        covariates = covariates.drop_duplicates(subset=['var'], keep='first').copy()
        n_after = len(covariates)
        if n_after != n_before:
            print(f"   ✓ Deduplicated covariates on var: {n_before} -> {n_after}")

    # Load cohort data
    print(f"\n📂 Loading cohort data from: {cohort_path}")
    cohort = pd.read_csv(cohort_path)
    print(f"   ✓ Loaded {len(cohort)} patient records")

    # Check for duplicate patient records (multiple events)
    print(f"\n🔍 Checking for multiple events per patient...")
    if 'patient_id' in cohort.columns:
        n_patients = cohort['patient_id'].nunique()
        n_records = len(cohort)
        print(f"   Unique patients: {n_patients}")
        print(f"   Total records: {n_records}")

        if n_records > n_patients:
            print(f"   ⚠️  Found {n_records - n_patients} duplicate patient records")
            print(f"   🔧 Keeping only FIRST event per patient...")

            event_col = 'had_event_on_bblockers'
            duration_col = 'duration_bblock_to_event_censoring'
            cohort = cohort.copy()
            cohort['_dedup_has_event'] = cohort[event_col].fillna(0).eq(1).astype(int)
            cohort['_dedup_duration_sort'] = np.where(
                cohort['_dedup_has_event'].eq(1),
                cohort[duration_col],
                -cohort[duration_col],
            )
            cohort = (
                cohort.sort_values(
                    ['patient_id', '_dedup_has_event', '_dedup_duration_sort'],
                    ascending=[True, False, True],
                    na_position='last',
                )
                .drop_duplicates(subset=['patient_id'], keep='first')
                .drop(columns=['_dedup_has_event', '_dedup_duration_sort'])
                .reset_index(drop=True)
            )
            print(f"   ✓ Reduced to {len(cohort)} records (one per patient)")

    # Check key columns
    print("\n🔍 Checking key columns...")
    required_cols = ['sex', 'qtc', 'duration_bblock_to_event_censoring', 'had_event_on_bblockers']
    for col in required_cols:
        if col not in cohort.columns:
            raise ValueError(f"Required column '{col}' not found")
        n_missing = cohort[col].isna().sum()
        print(f"   {col}: {len(cohort) - n_missing}/{len(cohort)} present ({100*(len(cohort)-n_missing)/len(cohort):.1f}%)")

    # Remove events at time=0 (pre-treatment events)
    print(f"\n🔍 Checking for time=0 events (pre-treatment)...")
    duration_col = 'duration_bblock_to_event_censoring'
    time_zero_events = (cohort[duration_col] == 0) & (cohort['had_event_on_bblockers'] == 1)
    n_time_zero = time_zero_events.sum()

    if n_time_zero > 0:
        print(f"   ⚠️  Found {n_time_zero} events at time=0 (pre-treatment history)")
        print(f"   🔧 Removing these records...")
        cohort = cohort[~time_zero_events].copy()
        print(f"   ✓ Removed {n_time_zero} time=0 events")
        print(f"   ✓ Remaining records: {len(cohort)}")
    else:
        print(f"   ✓ No time=0 events found")

    # Remove any negative durations
    negative_duration = cohort[duration_col] < 0
    n_negative = negative_duration.sum()
    if n_negative > 0:
        print(f"\n⚠️  Found {n_negative} records with negative duration")
        print(f"   🔧 Removing these records...")
        cohort = cohort[~negative_duration].copy()
        print(f"   ✓ Removed {n_negative} negative duration records")

    # Remove implausibly large durations (>75 yr on BB is not clinically plausible)
    # Handles data-entry artifacts such as implausible event/follow-up ages
    # that would otherwise dominate survival time.
    MAX_DURATION_YR = MAX_PLAUSIBLE_FOLLOWUP_YEARS
    implausible = implausible_duration(cohort[duration_col])
    n_implausible = int(implausible.sum())
    if n_implausible > 0:
        print(f"\n⚠️  Found {n_implausible} records with duration > {MAX_DURATION_YR} yr (likely data errors)")
        print(cohort.loc[implausible].groupby('cohort').size().rename('n').reset_index().to_string(index=False))
        print(f"   🔧 Removing these records...")
        cohort = cohort[~implausible].copy()
        print(f"   ✓ Removed {n_implausible} implausible duration records")

    # Verify event indicator coding
    print(f"\n🔍 Verifying event indicator coding...")
    n_events = cohort['had_event_on_bblockers'].sum()
    n_censored = (cohort['had_event_on_bblockers'] == 0).sum()
    event_rate = 100 * n_events / len(cohort)
    print(f"   Events (coded as 1): {n_events}")
    print(f"   Censored (coded as 0): {n_censored}")
    print(f"   Event rate: {event_rate:.1f}%")

    # Sanity check: event rate should be reasonable (5-40% typical for clinical cohorts)
    if event_rate < 5 or event_rate > 50:
        print(f"   ⚠️  WARNING: Event rate {event_rate:.1f}% seems unusual")
        print(f"   Expected range: 5-40%. Please verify event coding.")
    else:
        print(f"   ✓ Event rate looks reasonable")

    # Merge on variant_id = var
    print("\n🔗 Merging covariates with cohort data...")

    if 'variant_id' in cohort.columns and 'var' in covariates.columns:
        cohort['variant_id_clean'] = cohort['variant_id'].astype(str).str.strip().str.upper()
        covariates['var_clean'] = covariates['var'].astype(str).str.strip().str.upper()

        merged = cohort.merge(
            covariates,
            left_on='variant_id_clean',
            right_on='var_clean',
            how='left',
            suffixes=('', '_cov')
        )

        n_with_covariates = merged['var'].notna().sum()
        print(f"   ✓ Merged: {len(merged)} patients")
        print(f"   ✓ With covariates: {n_with_covariates} ({100*n_with_covariates/len(merged):.1f}%)")
    else:
        raise ValueError("Required merge columns not found")

    # CODE SEX: 0=female, 1=male
    print(f"\n🔧 Coding sex variable...")
    if 'sex' in merged.columns:
        merged['sex_numeric'] = merged['sex'].apply(code_sex_numeric)
        n_male = int((merged['sex_numeric'] == 1).sum())
        n_female = int((merged['sex_numeric'] == 0).sum())
        n_unknown = int(merged['sex_numeric'].isna().sum())
        print(f"   ✓ Sex coded as: 0=Female (n={n_female}), 1=Male (n={n_male})")
        if n_unknown:
            print(f"   ℹ️  Unknown/unsupported sex values set to missing: n={n_unknown}")

    # CODE QTC: per 10ms increase
    # ------------------------------------------------------------------
    # QTc cleaning policy (applied before scaling):
    #   1. Biologically impossible values (>1000 ms) are treated as data
    #      entry errors and set to NaN. These are flagged for query rather
    #      than winsorized because a value like 1823 ms is almost
    #      certainly a decimal-placement error, not a true extreme.
    #   2. Remaining values are winsorized to the range [300, 600] ms.
    #      The upper cap matters most: QTc > 600 ms sits in a tail where
    #      a linear coefficient has no meaningful interpretation (all such
    #      patients are already at extremely high event risk regardless of
    #      exact value), so the cap bounds the leverage of a handful of
    #      peri-event outliers on the QTc HR. 300 ms is a lower plausibility
    #      bound — values below this are almost always measurement errors.
    # The original unchanged QTc is preserved in `qtc_original_ms` for
    # sensitivity analyses.
    # ------------------------------------------------------------------
    print(f"\n🔧 Coding QTc variable...")
    if 'qtc' in merged.columns:
        merged['qtc_original_ms'] = merged['qtc'].copy()

        # rules/qtc.py: values above 1,000 ms set to missing, the rest limited to 300-600 ms
        merged['qtc'], impossible_mask, low_mask, high_mask = qtc_rules.clean_ms(merged['qtc'])
        n_impossible, n_low, n_high = int(impossible_mask.sum()), int(low_mask.sum()), int(high_mask.sum())
        if n_impossible:
            print(f"   ⚠️  Dropped {n_impossible} QTc value(s) > {QTC_IMPLAUSIBLE_ABOVE_MS} ms as likely data entry errors:")
            print(merged.loc[impossible_mask].groupby('cohort').size().rename('n').reset_index().to_string(index=False))
        if n_low or n_high:
            print(f"   ℹ️  Winsorized QTc to [{QTC_MIN_MS}, {QTC_MAX_MS}] ms: {n_low} below, {n_high} above")
        merged['qtc_was_winsorized'] = (low_mask | high_mask).astype(int)

        print(f"   Post-cleaning QTc range: {merged['qtc'].min():.1f} - {merged['qtc'].max():.1f} ms")
        merged['qtc_per_10ms'] = merged['qtc'] / 10.0  # Per 10ms increase
        print(f"   ✓ QTc coded per 10ms: range {merged['qtc_per_10ms'].min():.2f} - {merged['qtc_per_10ms'].max():.2f}")
        print(f"   ✓ Interpretation: HR represents risk per 10ms increase in QTc")

    # --------------------------------------------------------------
    # Rescale variant-specific covariates for clinical interpretability
    # --------------------------------------------------------------
    # peak_tail and traff_score are on a 0-4 scale (0=WT, 4=fully dysfunctional).
    # Report HRs per 10% of functional range = per 0.4-unit increment.
    # LQT2_penetrance_adj is on a 0-1 probability scale.
    # Report HRs per 10 percentage points = per 0.1-unit increment.
    # These rescalings do NOT change statistical significance, only the HR
    # magnitude and CI width as displayed (per 1 unit = full-range jump,
    # which is clinically meaningless and produces absurdly wide CIs).
    # --------------------------------------------------------------
    # Raw columns preserved as <name>_raw for KM stratification; the primary
    # column is rescaled so HRs from the Cox fit are per 10%/per 10 pp.
    print(f"\n🔧 Rescaling variant-specific covariates to clinically interpretable units...")
    if 'peak_tail' in merged.columns:
        merged['peak_tail_raw'] = merged['peak_tail'].copy()
        merged['peak_tail'] = current_loss_per_10pct(merged['peak_tail'])
        print(f"   ✓ peak_tail rescaled: HR is now per 10% of functional range (raw preserved in peak_tail_raw)")
    if 'traff_score' in merged.columns:
        merged['traff_score_raw'] = merged['traff_score'].copy()
        merged['traff_score'] = trafficking_loss_per_10pct(merged['traff_score'])
        print(f"   ✓ traff_score rescaled: HR is now per 10% of functional range")
    if 'LQT2_penetrance_adj' in merged.columns:
        merged['LQT2_penetrance_adj_raw'] = merged['LQT2_penetrance_adj'].copy()
        merged['LQT2_penetrance_adj'] = per_model_unit('LQT2_penetrance_adj', merged['LQT2_penetrance_adj'])
        print(f"   ✓ LQT2_penetrance_adj rescaled: HR is now per 10 percentage points")

    # Set global event counts
    event_counter.set_global(n=len(merged), events=int(merged['had_event_on_bblockers'].sum()))

    if save_cleaned:
        output_path = output_dir / "merged_survival_data_cleaned.csv"
        merged.to_csv(output_path, index=False)
        print(f"\n💾 Saved cleaned data to: {output_path}")

    return merged


def generate_diagnostic_table(df: pd.DataFrame, output_dir: Path):
    """Generate diagnostic table comparing covariate means by event status."""
    print("\n" + "=" * 80)
    print("DIAGNOSTIC TABLE: COVARIATE MEANS BY EVENT STATUS")
    print("=" * 80)

    events = df[df['had_event_on_bblockers'] == 1]
    no_events = df[df['had_event_on_bblockers'] == 0]

    continuous_vars = [
        ('qtc_original_ms', 'QTc (ms)'),
        ('qtc_per_10ms', 'QTc (per 10ms)'),
        ('peak_tail', 'Peak-tail dysfunction (per 10% range)'),
        ('traff_score', 'Trafficking dysfunction (per 10% range)'),
        ('LQT2_penetrance_adj', 'Bayesian LQT2 penetrance (per 10 pp)'),
        ('age_diagnosis_bblock', 'Age at diagnosis'),
    ]

    rows = []
    print("\n" + "-" * 80)
    print(f"{'Variable':<30} {'Events (n={})'.format(len(events)):<20} {'No Events (n={})'.format(len(no_events)):<20} {'P-value':<10}")
    print("-" * 80)

    for var, label in continuous_vars:
        if var not in df.columns:
            continue

        events_data = events[var].dropna()
        no_events_data = no_events[var].dropna()

        if len(events_data) == 0 or len(no_events_data) == 0:
            continue

        events_mean = events_data.mean()
        events_std = events_data.std()
        no_events_mean = no_events_data.mean()
        no_events_std = no_events_data.std()

        # Mann-Whitney U test
        _, p_value = stats.mannwhitneyu(events_data, no_events_data, alternative='two-sided')

        sig = "***" if p_value < 0.001 else ("**" if p_value < 0.01 else ("*" if p_value < 0.05 else ""))

        print(f"{label:<30} {events_mean:7.2f} ± {events_std:6.2f}   {no_events_mean:7.2f} ± {no_events_std:6.2f}   {p_value:8.4f} {sig}")

        rows.append({
            'Variable': label,
            'Events_N': len(events_data),
            'Events_Mean': events_mean,
            'Events_SD': events_std,
            'NoEvents_N': len(no_events_data),
            'NoEvents_Mean': no_events_mean,
            'NoEvents_SD': no_events_std,
            'P_Value': p_value,
            'Significant': sig
        })

    # Check QTc direction
    if 'qtc_original_ms' in df.columns:
        qtc_events = events['qtc_original_ms'].dropna().mean()
        qtc_no_events = no_events['qtc_original_ms'].dropna().mean()

        print("\n" + "=" * 80)
        if qtc_events > qtc_no_events:
            print("✓ QTc direction: Higher QTc in events group (biologically expected)")
        else:
            print("⚠️  WARNING: Lower QTc in events group (unexpected - check data)")
        print("=" * 80)

    # Save diagnostic table
    if rows:
        diag_df = pd.DataFrame(rows)
        diag_path = output_dir / "diagnostic_covariate_means_by_event.csv"
        diag_df.to_csv(diag_path, index=False)
        print(f"\n💾 Saved diagnostic table to: {diag_path}")

    return rows


def generate_primary_inclusion_table(
    df: pd.DataFrame,
    model_covariates: List[str],
    output_dir: Path,
) -> pd.DataFrame:
    """Summarize primary-model included vs excluded cleaned-cohort patients."""
    print("\n" + "=" * 80)
    print("PRIMARY MODEL INCLUDED VS EXCLUDED TABLE")
    print("=" * 80)

    duration_col = 'duration_bblock_to_event_censoring'
    event_col = 'had_event_on_bblockers'
    required_cols = [duration_col, event_col] + model_covariates
    required_cols = [col for col in required_cols if col in df.columns]

    included_mask = df[required_cols].notna().all(axis=1) & df[duration_col].gt(0)
    included = df[included_mask].copy()
    excluded = df[~included_mask].copy()

    def count_pct(count: int, denom: int) -> str:
        if denom == 0:
            return "0/0 (NA)"
        return f"{count}/{denom} ({100 * count / denom:.1f}%)"

    def mean_sd(series: pd.Series) -> str:
        values = pd.to_numeric(series, errors='coerce').dropna()
        if len(values) == 0:
            return "NA"
        return f"{values.mean():.1f} +/- {values.std():.1f} (n={len(values)})"

    def median_iqr(series: pd.Series, positive_only: bool = False) -> str:
        values = pd.to_numeric(series, errors='coerce').dropna()
        if positive_only:
            values = values[values > 0]
        if len(values) == 0:
            return "NA"
        return f"{values.median():.1f} [{values.quantile(0.25):.1f}-{values.quantile(0.75):.1f}] (n={len(values)})"

    def group_values(data: pd.DataFrame) -> Dict[str, str]:
        n = len(data)
        sex_available = int(data['sex_numeric'].notna().sum()) if 'sex_numeric' in data.columns else 0
        return {
            "Patients, n": str(n),
            "Breakthrough events, n (%)": count_pct(int(data[event_col].sum()), n),
            "Female sex, n/available (%)": count_pct(int(data['sex_numeric'].eq(0).sum()), sex_available),
            "Male sex, n/available (%)": count_pct(int(data['sex_numeric'].eq(1).sum()), sex_available),
            "Age at beta-blocker start, mean +/- SD": mean_sd(data['age_diagnosis_bblock']) if 'age_diagnosis_bblock' in data.columns else "NA",
            "QTc, mean +/- SD": mean_sd(data['qtc_original_ms']) if 'qtc_original_ms' in data.columns else "NA",
            "Positive follow-up, median [IQR] years": median_iqr(data[duration_col], positive_only=True),
            "Peak-tail data available, n (%)": count_pct(int(data['peak_tail'].notna().sum()), n) if 'peak_tail' in data.columns else "NA",
            "Trafficking data available, n (%)": count_pct(int(data['traff_score'].notna().sum()), n) if 'traff_score' in data.columns else "NA",
            "Bayesian penetrance available, n (%)": count_pct(int(data['LQT2_penetrance_adj'].notna().sum()), n) if 'LQT2_penetrance_adj' in data.columns else "NA",
        }

    included_values = group_values(included)
    excluded_values = group_values(excluded)

    rows = []
    for characteristic in included_values:
        rows.append({
            "Characteristic": characteristic,
            f"Primary model included (N={len(included)})": included_values[characteristic],
            f"Excluded from primary model (N={len(excluded)})": excluded_values[characteristic],
            "Notes": "",
        })

    for cohort_name in sorted(df['cohort'].dropna().unique()) if 'cohort' in df.columns else []:
        rows.append({
            "Characteristic": f"Cohort: {cohort_name}, n (%)",
            f"Primary model included (N={len(included)})": count_pct(int(included['cohort'].eq(cohort_name).sum()), len(included)),
            f"Excluded from primary model (N={len(excluded)})": count_pct(int(excluded['cohort'].eq(cohort_name).sum()), len(excluded)),
            "Notes": "",
        })

    exclusion_reasons = {
        "Excluded reason: missing/non-positive follow-up": df[duration_col].isna() | df[duration_col].le(0),
        "Excluded reason: missing/unsupported sex": df['sex_numeric'].isna() if 'sex_numeric' in df.columns else pd.Series(False, index=df.index),
        "Excluded reason: missing QTc": df['qtc_per_10ms'].isna() if 'qtc_per_10ms' in df.columns else pd.Series(False, index=df.index),
        "Excluded reason: missing peak-tail data": df['peak_tail'].isna() if 'peak_tail' in df.columns else pd.Series(False, index=df.index),
    }
    for reason, reason_mask in exclusion_reasons.items():
        rows.append({
            "Characteristic": reason,
            f"Primary model included (N={len(included)})": count_pct(0, len(included)),
            f"Excluded from primary model (N={len(excluded)})": count_pct(int((~included_mask & reason_mask).sum()), len(excluded)),
            "Notes": "Reasons are non-mutually exclusive.",
        })

    table = pd.DataFrame(rows)
    csv_path = output_dir / "table1_primary_included_vs_excluded.csv"
    md_path = output_dir / "table1_primary_included_vs_excluded.md"
    table.to_csv(csv_path, index=False)
    with open(md_path, 'w') as f:
        f.write("| " + " | ".join(table.columns) + " |\n")
        f.write("| " + " | ".join(["---"] * len(table.columns)) + " |\n")
        for _, row in table.iterrows():
            f.write("| " + " | ".join(str(row[col]) for col in table.columns) + " |\n")
    print(f"   Included: N={len(included)}, events={int(included[event_col].sum())}")
    print(f"   Excluded: N={len(excluded)}, events={int(excluded[event_col].sum())}")
    print(f"💾 Saved primary inclusion table to: {csv_path}")
    print(f"💾 Saved primary inclusion table markdown to: {md_path}")
    return table


def optimism_corrected_c_cox(
    df: pd.DataFrame,
    covariates: List[str],
    duration_col: str = 'duration_bblock_to_event_censoring',
    event_col: str = 'had_event_on_bblockers',
    n_bootstrap: int = 200,
    random_state: int = 42,
) -> dict:
    """Harrell's optimism-corrected concordance for a Cox model.

    For each bootstrap resample b:
      1. Refit a CoxPHFitter on the resample.
      2. C_boot_on_boot = apparent C of the refit on the resample.
      3. C_boot_on_orig = concordance of the refit applied to the ORIGINAL
         full data (partial hazard as risk score).
      4. Optimism_b = C_boot_on_boot - C_boot_on_orig.
    Mean optimism averaged over successful iterations; corrected C =
    apparent C (full-data fit, full-data eval) - mean optimism.

    Reference: Harrell (2015), Regression Modeling Strategies, Ch. 5.
    """
    model_data = df[[duration_col, event_col] + covariates].dropna()
    model_data = model_data[model_data[duration_col] > 0].copy()
    if len(model_data) < 10:
        return {'apparent_c': np.nan, 'mean_optimism': np.nan,
                'corrected_c': np.nan, 'n_successful_iterations': 0}

    # Apparent C: full-data fit, full-data eval
    cph_full = CoxPHFitter()
    cph_full.fit(model_data, duration_col=duration_col, event_col=event_col)
    apparent_c = float(cph_full.concordance_index_)

    rng = np.random.RandomState(random_state)
    optimism_vals = []
    n = len(model_data)

    # The original data has a clean monotonic integer index after reset;
    # keep a reference copy for scoring the bootstrap-fit models.
    orig_reset = model_data.reset_index(drop=True)

    for i in range(n_bootstrap):
        idx = rng.choice(n, size=n, replace=True)
        # CRITICAL: reset_index on the bootstrap sample. lifelines'
        # internal concordance/predict methods produce incorrect results
        # when the DataFrame index has duplicates (which it will after
        # sampling with replacement). Without this reset, c_on_boot comes
        # back near 0.5 and the optimism estimate is nonsensical.
        boot_df = model_data.iloc[idx].reset_index(drop=True)
        try:
            cph_b = CoxPHFitter()
            cph_b.fit(boot_df, duration_col=duration_col, event_col=event_col)
            # Apparent on bootstrap
            c_on_boot = float(cph_b.concordance_index_)
            # Generalisation to original data: use partial hazard as score.
            # Higher partial hazard => higher risk => shorter survival, so
            # we negate to match concordance_index's orientation.
            risk = cph_b.predict_partial_hazard(orig_reset)
            c_on_orig = concordance_index(
                orig_reset[duration_col],
                -risk,
                orig_reset[event_col],
            )
            optimism_vals.append(c_on_boot - c_on_orig)
        except Exception:
            continue

    if not optimism_vals:
        return {'apparent_c': apparent_c, 'mean_optimism': np.nan,
                'corrected_c': apparent_c, 'n_successful_iterations': 0}

    mean_opt = float(np.mean(optimism_vals))
    return {
        'apparent_c': apparent_c,
        'mean_optimism': mean_opt,
        'corrected_c': float(apparent_c - mean_opt),
        'n_successful_iterations': len(optimism_vals),
        'optimism_values': np.array(optimism_vals),
    }


def fit_cox_model(
    df: pd.DataFrame,
    covariates: List[str],
    model_name: str,
    output_dir: Path,
    check_ph: bool = True
) -> Optional[CoxPHFitter]:
    """
    Fit Cox proportional hazards model with proper diagnostics.
    """
    print(f"\n{'=' * 80}")
    print(f"FITTING COX MODEL: {model_name}")
    print("=" * 80)

    # Prepare data
    required_cols = ['duration_bblock_to_event_censoring', 'had_event_on_bblockers'] + covariates
    model_data = df[required_cols].dropna()
    model_data = model_data[model_data['duration_bblock_to_event_censoring'] > 0].copy()

    print(f"\n📊 Model data:")
    print(f"   Patients: {len(model_data)}")
    print(f"   Events: {model_data['had_event_on_bblockers'].sum()}")
    print(f"   Censored: {len(model_data) - model_data['had_event_on_bblockers'].sum()}")
    print(f"   Covariates: {', '.join(covariates)}")

    if len(model_data) < 10:
        print("   ⚠️  Too few complete cases")
        return None

    # Fit Cox model
    cph = CoxPHFitter()

    try:
        cph.fit(
            model_data,
            duration_col='duration_bblock_to_event_censoring',
            event_col='had_event_on_bblockers'
        )

        print("\n✓ Model fitted successfully")

        # Print summary
        print("\n" + "-" * 80)
        print("MODEL SUMMARY")
        print("-" * 80)
        print(cph.summary)

        # Model fit statistics
        print("\n" + "-" * 80)
        print("FIT STATISTICS")
        print("-" * 80)
        print(f"  AIC (partial): {cph.AIC_partial_:.2f}")
        print(f"  Log-likelihood: {cph.log_likelihood_:.2f}")
        print(f"  Concordance (apparent, in-sample): {cph.concordance_index_:.3f}")

        # Optimism-corrected C (Harrell bootstrap). In-sample concordance is
        # optimistic with this many events; bootstrap correction gives a
        # better point estimate of out-of-sample performance. See
        # `optimism_corrected_c_cox` docstring for the algorithm.
        try:
            oc = optimism_corrected_c_cox(
                model_data,
                covariates,
                n_bootstrap=200,
                random_state=42,
            )
            if oc['n_successful_iterations'] > 0:
                cph._optimism_corrected_c = oc  # stash for downstream use
                print(f"  Concordance (optimism-corrected, B={oc['n_successful_iterations']}): "
                      f"{oc['corrected_c']:.3f}  "
                      f"(mean optimism = {oc['mean_optimism']:.3f})")
        except Exception as e:
            print(f"  ⚠️  Optimism correction failed: {e}")

        # Check proportional hazards assumption
        if check_ph and len(covariates) > 0:
            print("\n" + "-" * 80)
            print("PROPORTIONAL HAZARDS ASSUMPTION TEST (Schoenfeld Residuals)")
            print("-" * 80)

            try:
                ph_test = proportional_hazard_test(
                    cph,
                    model_data,
                    time_transform='rank'
                )

                ph_summary = ph_test.summary
                print(ph_test)

                # Check for violations
                violations = ph_summary[ph_summary['p'] < 0.05]
                if len(violations) > 0:
                    print(f"\n⚠️  PH assumption violated for: {', '.join(violations.index.tolist())}")
                    print("   Consider stratification or time-varying effects")
                else:
                    print("\n✓ PH assumption satisfied for all covariates")

                # Save PH test results
                ph_path = output_dir / f"ph_test_{model_name.replace(' ', '_').lower()}.csv"
                ph_summary.to_csv(ph_path)
                print(f"\n💾 Saved PH test to: {ph_path}")

            except Exception as e:
                print(f"   Could not perform PH test: {e}")

        return cph

    except Exception as e:
        print(f"\n❌ Error fitting model: {e}")
        import traceback
        traceback.print_exc()
        return None


def fit_multivariable_cox(
    df: pd.DataFrame,
    covariates: List[str],
    output_dir: Path
) -> Optional[CoxPHFitter]:
    """Fit multivariable Cox model with all specified covariates."""
    return fit_cox_model(df, covariates, "Multivariable Cox", output_dir, check_ph=True)


def fit_individual_feature_models(
    df: pd.DataFrame,
    features_to_test: List[str],
    base_covariates: List[str],
    output_dir: Path
) -> pd.DataFrame:
    """
    Fit individual feature models: each feature + sex + QTc.
    Report both per-feature maximal complete-case models and a fixed common
    subset for like-for-like AIC comparison.
    """
    print("\n" + "=" * 80)
    print("INDIVIDUAL FEATURE MODELS (EACH FEATURE + SEX + QTC)")
    print("=" * 80)

    endpoint_cols = ['duration_bblock_to_event_censoring', 'had_event_on_bblockers']

    def complete_cases(required_cols: List[str]) -> pd.DataFrame:
        complete_data = df[required_cols].dropna()
        return complete_data[complete_data['duration_bblock_to_event_censoring'] > 0].copy()

    def base_row(subset_type: str, feature: str, data: pd.DataFrame, model: CoxPHFitter) -> Dict:
        return {
            'Subset_Type': subset_type,
            'Feature': feature,
            'Model': f'Base (Sex + QTc) on {feature} subset' if feature else 'Base (Sex + QTc)',
            'Features': ', '.join(base_covariates),
            'Is_Base_Model': True,
            'N': len(data),
            'Events': int(data['had_event_on_bblockers'].sum()),
            'AIC': model.AIC_partial_,
            'Base_AIC': model.AIC_partial_,
            'Delta_AIC': 0.0,
            'Concordance': model.concordance_index_,
            'LR_Chi2': np.nan,
            'LR_P': np.nan,
        }

    def feature_row(
        subset_type: str,
        feature: str,
        data: pd.DataFrame,
        model: CoxPHFitter,
        base_model: CoxPHFitter
    ) -> Dict:
        coef = model.summary.loc[feature, 'coef']
        se = model.summary.loc[feature, 'se(coef)']
        p = model.summary.loc[feature, 'p']
        hr = np.exp(coef)
        ci_lower = np.exp(coef - 1.96 * se)
        ci_upper = np.exp(coef + 1.96 * se)
        lr_chi2, lr_p = likelihood_ratio_test(model, base_model, df=1)

        row = {
            'Subset_Type': subset_type,
            'Feature': feature,
            'Model': f'{feature} + Sex + QTc',
            'Features': ', '.join(base_covariates + [feature]),
            'Is_Base_Model': False,
            'N': len(data),
            'Events': int(data['had_event_on_bblockers'].sum()),
            'AIC': model.AIC_partial_,
            'Base_AIC': base_model.AIC_partial_,
            'Delta_AIC': model.AIC_partial_ - base_model.AIC_partial_,
            'Concordance': model.concordance_index_,
            'Feature_HR': hr,
            'Feature_CI_Lower': ci_lower,
            'Feature_CI_Upper': ci_upper,
            'Feature_P': p,
            'LR_Chi2': lr_chi2,
            'LR_P': lr_p,
        }
        row[f'{feature}_HR'] = hr
        row[f'{feature}_CI_Lower'] = ci_lower
        row[f'{feature}_CI_Upper'] = ci_upper
        row[f'{feature}_P'] = p
        return row

    per_feature_results = []
    print("\n📊 Per-feature maximal complete-case models:")
    print(f"   Base covariates: {', '.join(base_covariates)}")
    print(f"   Features to test: {', '.join(features_to_test)}")

    for feature in features_to_test:
        required_cols = endpoint_cols + base_covariates + [feature]
        feature_data = complete_cases(required_cols)

        print(f"\n{'-' * 80}")
        print(f"PER-FEATURE SUBSET: {feature} + Sex + QTc")
        print("-" * 80)
        print(f"   Patients: {len(feature_data)}")
        print(f"   Events: {int(feature_data['had_event_on_bblockers'].sum()) if len(feature_data) else 0}")

        if len(feature_data) < 10:
            print("   ⚠️  Too few complete cases")
            continue

        base_model = fit_cox_model(
            feature_data,
            base_covariates,
            f"Base ({feature} subset)",
            output_dir,
            check_ph=False
        )
        model = fit_cox_model(
            feature_data,
            base_covariates + [feature],
            f"{feature} per-feature subset",
            output_dir,
            check_ph=False
        )

        if base_model is not None:
            per_feature_results.append(base_row('per_feature', feature, feature_data, base_model))
        if base_model is not None and model is not None and feature in model.summary.index:
            per_feature_results.append(feature_row('per_feature', feature, feature_data, model, base_model))

    per_feature_df = pd.DataFrame(per_feature_results)
    if len(per_feature_df) > 0:
        print("\n" + "=" * 80)
        print("INDIVIDUAL FEATURE MODELS: PER-FEATURE MAXIMAL SUBSETS")
        print("=" * 80)
        print(per_feature_df.to_string(index=False))
        per_feature_path = output_dir / "individual_feature_models_per_feature_subset.csv"
        per_feature_df.to_csv(per_feature_path, index=False)
        print(f"\n💾 Saved per-feature comparison to: {per_feature_path}")

    common_results = []
    all_needed_cols = endpoint_cols + base_covariates + features_to_test
    common_data = complete_cases(all_needed_cols)

    print(f"\n📊 Common complete-case subset for like-for-like comparison:")
    print(f"   Patients: {len(common_data)}")
    print(f"   Events: {int(common_data['had_event_on_bblockers'].sum()) if len(common_data) else 0}")
    print(f"   Base covariates: {', '.join(base_covariates)}")
    print(f"   Features to test: {', '.join(features_to_test)}")

    if len(common_data) >= 10:
        print(f"\n{'-' * 80}")
        print("COMMON SUBSET BASE MODEL: Sex + QTc")
        print("-" * 80)
        common_base_model = fit_cox_model(common_data, base_covariates, "Base common subset", output_dir, check_ph=False)

        if common_base_model is not None:
            common_results.append(base_row('common', '', common_data, common_base_model))

            for feature in features_to_test:
                print(f"\n{'-' * 80}")
                print(f"COMMON SUBSET MODEL: {feature} + Sex + QTc")
                print("-" * 80)

                model = fit_cox_model(
                    common_data,
                    base_covariates + [feature],
                    f"{feature} common subset",
                    output_dir,
                    check_ph=False
                )

                if model is not None and feature in model.summary.index:
                    common_results.append(feature_row('common', feature, common_data, model, common_base_model))
    else:
        print("   ⚠️  Too few complete cases for common-subset models")

    common_df = pd.DataFrame(common_results)
    if len(common_df) > 0:
        print("\n" + "=" * 80)
        print("INDIVIDUAL FEATURE MODELS: COMMON SUBSET")
        print("=" * 80)
        print(common_df.to_string(index=False))

        common_path = output_dir / "individual_feature_models_common_subset.csv"
        common_df.to_csv(common_path, index=False)
        print(f"\n💾 Saved common-subset comparison to: {common_path}")

        compatibility_path = output_dir / "individual_feature_models_comparison.csv"
        common_df.to_csv(compatibility_path, index=False)
        print(f"💾 Saved legacy comparison filename to: {compatibility_path}")

    return per_feature_df


def plot_forest_plot_multivariable(
    model: CoxPHFitter,
    output_dir: Path,
    filename: str = "forest_plot_hazard_ratios_fixed.png",
    n_subset: Optional[int] = None,
    events_subset: Optional[int] = None,
):
    """Create forest plot for the primary multivariable Cox model.

    Uses a logarithmic hazard-ratio axis (standard for forest plots so a
    reader sees a 1.20 HR and a 1.12 HR on equivalent visual footing) and
    pulls colors and tick conventions from ``figure_style``.
    """
    print("\n" + "=" * 80)
    print("FOREST PLOT: MULTIVARIABLE MODEL")
    print("=" * 80)

    try:
        from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

        try:
            from kcnh2_breakthrough.figures.style import (  # type: ignore
                apply_default_style,
                color_for_p,
                forest_log_xticks,
                forest_xlim,
                hr_p_label,
                REFERENCE,
            )
            apply_default_style()
            _have_style = True
        except Exception:
            _have_style = False
            REFERENCE = "black"

        summary = model.summary.copy()
        preferred_order = ['peak_tail', 'qtc_per_10ms', 'sex_numeric']
        ordered_rows = [row for row in preferred_order if row in summary.index]
        ordered_rows.extend([row for row in summary.index if row not in ordered_rows])
        summary = summary.loc[ordered_rows]

        hr = np.exp(summary['coef'])
        ci_lower = np.exp(summary['coef'] - 1.96 * summary['se(coef)'])
        ci_upper = np.exp(summary['coef'] + 1.96 * summary['se(coef)'])
        p_values = summary['p']

        fig, ax = plt.subplots(figsize=(10.5, max(4.5, len(hr) * 0.9)))

        y_positions = list(range(len(hr)))
        if _have_style:
            colors = [color_for_p(p) for p in p_values]
        else:
            colors = ['darkred' if p < 0.05 else 'gray' for p in p_values]

        for i, (idx, hr_val) in enumerate(hr.items()):
            is_significant = bool(p_values.iloc[i] < 0.05)
            marker = 'o' if is_significant else 's'
            ax.errorbar(
                hr_val, i,
                xerr=[[hr_val - ci_lower.iloc[i]], [ci_upper.iloc[i] - hr_val]],
                fmt=marker,
                markersize=9,
                capsize=4,
                capthick=1.6,
                color=colors[i],
                ecolor=colors[i],
                markerfacecolor=colors[i] if is_significant else 'white',
                markeredgecolor=colors[i],
                markeredgewidth=1.8,
                linewidth=1.8,
            )

        ax.axvline(x=1, color=REFERENCE, linestyle='--', linewidth=1.0, alpha=0.7)

        ax.set_yticks(y_positions)
        ax.set_yticklabels([label_covariate(idx) for idx in hr.index])
        ax.invert_yaxis()
        ax.set_xlabel('Hazard ratio (95% CI), log scale', fontsize=11, fontweight='bold')

        title = 'Primary multivariable Cox model'
        subtitle_bits = []
        if n_subset is not None:
            subtitle_bits.append(f'N = {n_subset:,}')
        if events_subset is not None:
            subtitle_bits.append(f'events = {events_subset:,}')
        subtitle = '  |  '.join(subtitle_bits) if subtitle_bits else ''
        if subtitle:
            ax.set_title(f"{title}\n{subtitle}", fontsize=13, fontweight='bold', pad=14)
        else:
            ax.set_title(title, fontsize=13, fontweight='bold', pad=14)

        ax.grid(axis='x', alpha=0.35)

        # Log scale with canonical HR ticks.
        ax.set_xscale('log')
        all_values = list(ci_lower) + list(ci_upper) + [1.0]
        if _have_style:
            ax.set_xlim(*forest_xlim(all_values, pad_factor=1.18))
            ticks = forest_log_xticks(all_values)
        else:
            lo = min(all_values) / 1.18
            hi = max(all_values) * 1.18
            ax.set_xlim(lo, hi)
            ticks = [0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0]
            ticks = [t for t in ticks if lo <= t <= hi]
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(NullFormatter())

        ax.margins(y=0.35)

        # Right-side annotation column.
        ax.text(
            1.03, 1.02, 'HR (95% CI)\np-value',
            transform=ax.transAxes,
            ha='left', va='bottom',
            fontsize=9, fontweight='bold',
            clip_on=False
        )

        for i, idx in enumerate(hr.index):
            hr_val = float(hr.iloc[i])
            ci_l = float(ci_lower.iloc[i])
            ci_u = float(ci_upper.iloc[i])
            p_val = float(p_values.iloc[i])

            if _have_style:
                text = hr_p_label(hr_val, ci_l, ci_u, p_val)
            else:
                text = f"{hr_val:.2f} [{ci_l:.2f}-{ci_u:.2f}]\n{format_p_label(p_val)}"
            ax.text(
                1.03, i, text,
                transform=ax.get_yaxis_transform(),
                ha='left', va='center',
                fontsize=9,
                clip_on=False
            )

        # Direction-of-effect annotation under the axis.
        ax.annotate(
            "< lower hazard            higher hazard >",
            xy=(0.5, -0.18), xycoords='axes fraction',
            ha='center', va='top', fontsize=8.5, color='#555555',
        )

        fig.subplots_adjust(left=0.32, right=0.72, top=0.82, bottom=0.20)
        plot_path = output_dir / filename
        plt.savefig(plot_path, dpi=300, bbox_inches='tight')
        print(f"💾 Saved forest plot to: {plot_path}")
        plt.close()

    except Exception as e:
        print(f"❌ Error creating forest plot: {e}")
        import traceback
        traceback.print_exc()


def plot_forest_plot_individual_features(
    results_df: pd.DataFrame,
    output_dir: Path,
    filename: str = "individual_features_forest_plot_fixed.png",
    title: str = "Individual Feature Models: Hazard Ratios\n(Each feature tested separately, adjusted for Sex + QTc)",
):
    """Create forest plot for individual feature models."""
    print("\n" + "=" * 80)
    print("FOREST PLOT: INDIVIDUAL FEATURES (EACH + SEX + QTC)")
    print("=" * 80)

    # Extract HR data for non-base models
    plot_data = []
    for _, row in results_df.iterrows():
        is_base = str(row.get('Is_Base_Model', False)).lower() == 'true'
        if not is_base and row['Model'] != 'Base (Sex + QTc)':
            feature = row['Model'].replace(' + Sex + QTc', '')
            hr_col = f'{feature}_HR'
            display_feature = label_covariate(row.get('Feature', feature))

            if 'Feature_HR' in row and not pd.isna(row['Feature_HR']):
                plot_data.append({
                    'Feature': display_feature,
                    'HR': row['Feature_HR'],
                    'CI_Lower': row['Feature_CI_Lower'],
                    'CI_Upper': row['Feature_CI_Upper'],
                    'P': row['Feature_P'],
                    'LR_P': row.get('LR_P', np.nan),
                    'Delta_AIC': row['Delta_AIC']
                })
            elif hr_col in row and not pd.isna(row[hr_col]):
                plot_data.append({
                    'Feature': label_covariate(feature),
                    'HR': row[hr_col],
                    'CI_Lower': row[f'{feature}_CI_Lower'],
                    'CI_Upper': row[f'{feature}_CI_Upper'],
                    'P': row[f'{feature}_P'],
                    'LR_P': row.get('LR_P', np.nan),
                    'Delta_AIC': row['Delta_AIC']
                })

    if len(plot_data) == 0:
        print("   No features to plot")
        return

    plot_df = pd.DataFrame(plot_data)

    fig, ax = plt.subplots(figsize=(12, max(5.0, len(plot_df) * 1.0)))

    y_positions = range(len(plot_df))
    colors = ['darkblue' if p < 0.05 else 'gray' for p in plot_df['P']]

    # Plot error bars
    for i, (idx, row) in enumerate(plot_df.iterrows()):
        ax.errorbar(
            row['HR'], i,
            xerr=[[row['HR'] - row['CI_Lower']], [row['CI_Upper'] - row['HR']]],
            fmt='o',
            markersize=10,
            capsize=5,
            capthick=2,
            color=colors[i],
            ecolor=colors[i]
        )

    # Reference line
    ax.axvline(x=1, color='black', linestyle='--', linewidth=1.5, alpha=0.7)

    # Format
    ax.set_yticks(y_positions)
    ax.set_yticklabels(plot_df['Feature'])
    ax.set_xlabel('Hazard Ratio (95% CI)', fontsize=12, fontweight='bold')
    ax.set_title(title, fontsize=14, fontweight='bold', pad=20)
    ax.grid(axis='x', alpha=0.3)
    min_x = min(float(plot_df['CI_Lower'].min()), 1.0)
    max_x = max(float(plot_df['CI_Upper'].max()), 1.0)
    span = max_x - min_x
    ax.set_xlim(max(0, min_x - span * 0.12), max_x + span * 0.08)
    ax.margins(y=0.35)
    ax.text(
        1.03, 1.02, 'HR (95% CI), Wald p; LR p',
        transform=ax.transAxes,
        ha='left', va='bottom',
        fontsize=9, fontweight='bold',
        clip_on=False
    )

    # Add annotations
    for i, row in plot_df.iterrows():
        text = f"{row['HR']:.2f} [{row['CI_Lower']:.2f}-{row['CI_Upper']:.2f}]"
        if row['P'] < 0.001:
            text += " ***"
        elif row['P'] < 0.01:
            text += " **"
        elif row['P'] < 0.05:
            text += " *"
        lr_label = format_p_label(row['LR_P']) if not pd.isna(row['LR_P']) else "LR p=NA"
        text += f"\n{format_p_label(row['P'])}; {lr_label.replace('p', 'LR p', 1)}"

        ax.text(
            1.03, i, text,
            transform=ax.get_yaxis_transform(),
            ha='left', va='center',
            fontsize=9,
            clip_on=False
        )

    fig.subplots_adjust(left=0.36, right=0.70, top=0.78, bottom=0.16)
    plot_path = output_dir / filename
    plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    print(f"💾 Saved forest plot to: {plot_path}")
    plt.close()


def plot_kaplan_meier_stratified(
    df: pd.DataFrame,
    strata_dict: Dict[str, pd.Series],
    title: str,
    output_dir: Path,
    filename: str,
    event_counter: EventCounter,
    analysis_name: str,
    palette: Optional[Sequence[str]] = None,
    subset_caption: Optional[str] = None,
):
    """
    Plot stratified Kaplan-Meier curves with proper event counting.

    CRITICAL FIX: Filter data BEFORE applying strata masks to prevent index mismatches.
    """
    print(f"\n{'=' * 80}")
    print(f"KAPLAN-MEIER: {title}")
    print("=" * 80)

    # STEP 1: Filter to valid rows FIRST (before applying strata)
    required_cols = ['duration_bblock_to_event_censoring', 'had_event_on_bblockers']
    plot_data = df[required_cols].copy()

    # Remove rows with missing duration or event
    plot_data = plot_data.dropna(subset=required_cols)

    # Remove rows with duration <= 0
    plot_data = plot_data[plot_data['duration_bblock_to_event_censoring'] > 0].copy()

    # ASSERTION: Verify event counts before stratification
    total_events_in_plot_data = plot_data['had_event_on_bblockers'].sum()
    print(f"\n📊 Total patients for KM (after filtering): {len(plot_data)}")
    print(f"📊 Total events in filtered data: {total_events_in_plot_data}")

    # Validate data consistency
    assert plot_data['duration_bblock_to_event_censoring'].notnull().sum() >= total_events_in_plot_data, \
        "ERROR: Duration nulls inconsistent with event count!"

    try:
        from kcnh2_breakthrough.figures.style import apply_default_style  # type: ignore
        apply_default_style()
    except Exception:
        pass

    fig, ax = plt.subplots(figsize=(11, 7.5))
    if palette is not None and len(palette) >= len(strata_dict):
        colors = list(palette)[:len(strata_dict)]
    else:
        colors = plt.cm.Set2(range(len(strata_dict)))

    all_kmfs = []
    total_events_across_strata = 0

    for idx, (stratum_name, stratum_mask) in enumerate(strata_dict.items()):
        # CRITICAL FIX: Apply mask only to rows that exist in plot_data
        # Filter the original mask to only include indices that survived filtering
        valid_indices = plot_data.index.intersection(stratum_mask[stratum_mask].index)
        subset = plot_data.loc[valid_indices]

        n = len(subset)
        events = int(subset['had_event_on_bblockers'].sum())

        # NEVER redefine events - only count from the original event column
        total_events_across_strata += events

        if n == 0:
            print(f"\n⚠️  {stratum_name}: No patients")
            continue

        print(f"\n{stratum_name}:")
        print(f"   N: {n}")
        print(f"   Events: {events} ({100*events/n:.1f}%)")

        # ASSERTION: Verify subset has valid data
        assert subset['duration_bblock_to_event_censoring'].notnull().all(), \
            f"ERROR: Null durations in {stratum_name} subset!"
        assert subset['had_event_on_bblockers'].notnull().all(), \
            f"ERROR: Null events in {stratum_name} subset!"

        # Add to event counter
        event_counter.add_stratum(analysis_name, stratum_name, n, events)

        # Fit KM
        label = format_legend_label(stratum_name, n, events)

        kmf = KaplanMeierFitter()
        kmf.fit(
            durations=subset['duration_bblock_to_event_censoring'],
            event_observed=subset['had_event_on_bblockers'],
            label=label
        )

        # Plot
        kmf.plot_survival_function(
            ax=ax,
            ci_show=True,
            linewidth=2.5,
            color=colors[idx],
            alpha=0.8,
            show_censors=True,
            censor_styles={'ms': 3, 'marker': '+'}
        )

        all_kmfs.append(kmf)

    # CRITICAL VALIDATION: Sum of events across strata should match total
    print(f"\n📊 VALIDATION:")
    print(f"   Total events in filtered data: {total_events_in_plot_data}")
    print(f"   Sum of events across strata: {total_events_across_strata}")

    if total_events_across_strata != total_events_in_plot_data:
        print(f"\n⚠️  WARNING: Event count mismatch!")
        print(f"   This suggests {total_events_in_plot_data - total_events_across_strata} patients are missing stratum assignment")
    else:
        print(f"   ✓ Event counts match perfectly!")

    # Validate event counts don't exceed global maximum
    if not event_counter.validate_stratum(analysis_name):
        print("\n❌ STOPPING: Event count validation failed!")
        return

    # Format plot
    ax.set_xlabel('Time from beta-blocker initiation (years)', fontsize=11, fontweight='bold')
    ax.set_ylabel('Event-free survival', fontsize=11, fontweight='bold')

    full_title = title
    if subset_caption:
        full_title = f"{title}\n{subset_caption}"
    ax.set_title(full_title, fontsize=13, fontweight='bold', pad=16)

    # Move legend outside the plot box, top-right; lighter frame.
    ax.legend(
        loc='upper left',
        bbox_to_anchor=(1.02, 1.0),
        frameon=True, framealpha=0.92, fontsize=9,
        edgecolor='#999999',
    )
    ax.grid(alpha=0.3)
    ax.set_ylim([0, 1.02])

    # Add at-risk table
    try:
        add_at_risk_counts(*all_kmfs, ax=ax, rows_to_show=['At risk'])
    except Exception:
        pass

    fig.subplots_adjust(left=0.10, right=0.74, top=0.85, bottom=0.18)
    plot_path = output_dir / filename
    plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    print(f"\n💾 Saved KM plot to: {plot_path}")
    plt.close()


def analyze_qtc_categories(df: pd.DataFrame, output_dir: Path, event_counter: EventCounter):
    """
    Analyze by QTc bins: <480, 480 to <500, >=500 ms.

    Uses generic prepare_km_data() helper to ensure proper filtering and event counting.
    """
    print("\n" + "=" * 80)
    print("QTC INTERVAL ANALYSIS")
    print("=" * 80)

    if 'qtc_original_ms' not in df.columns:
        print("   ⚠️  QTc data not available")
        return

    # Use generic helper function to prepare data with QTc bins
    # Bins are left-closed: [0, 480), [480, 500), [500, inf). That follows the
    # usual clinical convention (QTc >= 500 ms is the high-risk group), so the
    # bins are deliberately unchanged -- but the labels previously read
    # '480-500 ms' and '>500 ms', which put the 16 carriers with QTc of exactly
    # 500 ms in a group labelled as excluding them. Labels now match the bins.
    qtc_bins = {
        'bins': [0, 480, 500, float('inf')],
        'labels': ['<480 ms', '480 to <500 ms', '>=500 ms'],
        'right': False,
        'include_lowest': True
    }

    df_qtc = prepare_km_data(
        df=df,
        covariate_col='qtc_original_ms',
        bins=qtc_bins,
        category_col_name='qtc_cat'
    )

    # Get total events for this subset
    global_total_events = int(df_qtc['had_event_on_bblockers'].sum())

    # Create strata masks
    strata = {label: df_qtc['qtc_cat'] == label for label in qtc_bins['labels']}

    # Compute events per stratum for validation
    print(f"\n📊 Computing events per stratum:")
    total_events_across_strata = 0
    for stratum_name, stratum_mask in strata.items():
        n_in_stratum = int(stratum_mask.sum())
        events_in_stratum = int(df_qtc.loc[stratum_mask, 'had_event_on_bblockers'].sum())
        total_events_across_strata += events_in_stratum
        print(f"   {stratum_name}: n={n_in_stratum}, events={events_in_stratum}")

    print(f"\n📊 VALIDATION:")
    print(f"   Total events across strata: {total_events_across_strata}")
    print(f"   Global total events in this subset: {global_total_events}")

    # Check: Sum of events across strata should equal global total
    if total_events_across_strata != global_total_events:
        print(f"   ⚠️  Warning: Strata events ({total_events_across_strata}) != global events ({global_total_events})")
        print(f"      This may indicate some events in categories with missing bin assignment")
    else:
        print(f"   ✓ Event counts match!")

    plot_kaplan_meier_stratified(
        df=df_qtc,
        strata_dict=strata,
        title='Kaplan-Meier by QTc Interval (<480, 480 to <500, >=500 ms)',
        output_dir=output_dir,
        filename='km_stratified_kaplan-meier_by_qtc_interval_<480,480-500,>500_ms_fixed.png',
        event_counter=event_counter,
        analysis_name='QTc_categories'
    )


def analyze_peak_tail_dysfunction_categories(
    df: pd.DataFrame,
    output_dir: Path,
    event_counter: EventCounter,
    tertile_basis: str = 'model_subset',
    adjusted_covariates: Optional[List[str]] = None,
):
    """
    Analyze by peak-tail dysfunction using data-driven tertiles.

    Tertile construction (corrected in the v2 audit)
    ------------------------------------------------
    Two defects in the previous implementation produced tertile tables that
    could not be reproduced from the plotted cohort, and a published figure
    whose legend did not match the curves:

    1. ``pd.qcut`` boundaries were derived from **every row with a peak-tail
       value** (n = 742 in the current build), including rows with missing or
       non-positive follow-up that are then dropped before plotting. The cut
       points therefore came from a different population than the one shown.
    2. The resulting right-closed ``qcut`` edges were then applied with
       ``pd.cut(..., right=False)``, i.e. left-closed bins. Peak-tail values
       are variant-level and heavily tied, so boundary carriers were pushed
       into the wrong tertile wholesale (middle tertile 171 rather than 184).

    Both are fixed here: the cut points are computed on the **same rows that
    are plotted**, and the binning convention matches the convention the
    quantiles were derived under.

    ``tertile_basis`` controls which rows those are:

    * ``'model_subset'`` (default) — the rows entering the adjusted Cox model
      (peak-tail **and** sex **and** QTc complete, follow-up > 0). The figure
      and the headline hazard ratio then describe the same carriers, which is
      what makes the figure legend and the Results text self-consistent.
    * ``'peak_tail_available'`` — every carrier with a peak-tail value and
      positive follow-up, ignoring covariate completeness. This is the larger,
      previously plotted population; retained so the earlier figure can be
      reproduced on request.

    A machine-readable tertile table is written to
    ``peak_tail_tertile_table.csv`` so figure legends and manuscript text can
    be generated from the data rather than transcribed by hand.
    """
    print("\n" + "=" * 80)
    print("PEAK-TAIL DYSFUNCTION ANALYSIS")
    print("=" * 80)

    if tertile_basis not in {'model_subset', 'peak_tail_available'}:
        raise ValueError(
            f"tertile_basis must be 'model_subset' or 'peak_tail_available', got {tertile_basis!r}"
        )

    # Use the raw 0-4 peak_tail scale for KM stratification (peak_tail column
    # has been rescaled to per-10% for Cox; raw preserved in peak_tail_raw).
    peak_src = 'peak_tail_raw' if 'peak_tail_raw' in df.columns else 'peak_tail'
    if peak_src not in df.columns:
        print("   ⚠️  Peak tail data not available")
        return

    # Convert 0-4 dysfunction scale to percent of full functional range.
    df_temp = df.copy()
    peak_max = df_temp[peak_src].max()
    if peak_max <= 4.0:
        # 0-4 dysfunction scale -> 0-100% dysfunction.
        df_temp['peak_tail_pct'] = loss_percent(df_temp[peak_src])
        covariate_col = 'peak_tail_pct'
        print(f"   Converted peak_tail from 0-4 dysfunction scale to percent of full functional range (max was {peak_max:.3f})")
    else:
        covariate_col = peak_src
        print(f"   peak_tail already in percent-dysfunction format (max is {peak_max:.1f}%)")

    # ------------------------------------------------------------------
    # Step 1 - establish the rows that will actually be plotted, BEFORE
    # deriving any cut points from them.
    # ------------------------------------------------------------------
    if adjusted_covariates is None:
        adjusted_covariates = ['sex_numeric', 'qtc_per_10ms']

    basis_cols = ['duration_bblock_to_event_censoring', 'had_event_on_bblockers', covariate_col]
    if tertile_basis == 'model_subset':
        missing_cov = [c for c in adjusted_covariates if c not in df_temp.columns]
        if missing_cov:
            print(f"   ⚠️  Adjusted covariates missing ({missing_cov}); falling back to peak_tail_available basis")
            tertile_basis = 'peak_tail_available'
        else:
            basis_cols = basis_cols + list(adjusted_covariates)

    basis = df_temp[basis_cols].dropna()
    basis = basis[basis['duration_bblock_to_event_censoring'] > 0]

    print(f"\n🔍 Tertile basis: {tertile_basis}")
    print(f"   Rows defining the tertile cut points: {len(basis)}")
    print(f"   Events in those rows: {int(basis['had_event_on_bblockers'].sum())}")
    if tertile_basis == 'model_subset':
        print(f"   (peak-tail + {' + '.join(adjusted_covariates)} complete, follow-up > 0)")

    peak_data = basis[covariate_col]
    if len(peak_data) == 0:
        print("   ⚠️  No valid peak-tail dysfunction data")
        return

    print(f"   Min: {peak_data.min():.2f}% dysfunction")
    print(f"   25th percentile: {peak_data.quantile(0.25):.2f}% dysfunction")
    print(f"   Median: {peak_data.median():.2f}% dysfunction")
    print(f"   75th percentile: {peak_data.quantile(0.75):.2f}% dysfunction")
    print(f"   Max: {peak_data.max():.2f}% dysfunction")

    # ------------------------------------------------------------------
    # Step 2 - cut points from the plotted rows, applied with the matching
    # (right-closed) convention.
    # ------------------------------------------------------------------
    _, bin_edges = pd.qcut(peak_data, q=3, retbins=True, duplicates='drop')
    if len(bin_edges) < 4:
        print(f"   ⚠️  Peak-tail values too tied to form three tertiles (edges={bin_edges}); skipping")
        return

    print(f"   33rd percentile boundary: {bin_edges[1]:.2f}% dysfunction")
    print(f"   67th percentile boundary: {bin_edges[2]:.2f}% dysfunction")

    lower_edge = np.nextafter(bin_edges[0], -np.inf)
    peak_bins = {
        'bins': [lower_edge, bin_edges[1], bin_edges[2], bin_edges[3]],
        'labels': [
            f'Low dysfunction (≤{bin_edges[1]:.1f}% of range)',
            f'Medium dysfunction ({bin_edges[1]:.1f}-{bin_edges[2]:.1f}% of range)',
            f'High dysfunction (>{bin_edges[2]:.1f}% of range)'
        ],
        # qcut produces right-closed (a, b] intervals; bin with the same
        # convention so tied boundary values land in the intended tertile.
        'right': True,
        'include_lowest': True
    }

    df_basis = df_temp.loc[basis.index]
    df_peak = prepare_km_data(
        df=df_basis,
        covariate_col=covariate_col,
        bins=peak_bins,
        category_col_name='peak_cat'
    )

    # Get total events for this subset
    global_total_events = int(df_peak['had_event_on_bblockers'].sum())

    # Create strata masks
    strata = {
        peak_bins['labels'][0]: df_peak['peak_cat'] == peak_bins['labels'][0],
        peak_bins['labels'][1]: df_peak['peak_cat'] == peak_bins['labels'][1],
        peak_bins['labels'][2]: df_peak['peak_cat'] == peak_bins['labels'][2]
    }

    # Compute events per stratum for validation
    print(f"\n📊 Computing events per stratum:")
    total_events_across_strata = 0
    tertile_rows = []
    for stratum_name, stratum_mask in strata.items():
        n_in_stratum = int(stratum_mask.sum())
        events_in_stratum = int(df_peak.loc[stratum_mask, 'had_event_on_bblockers'].sum())
        total_events_across_strata += events_in_stratum
        print(f"   {stratum_name}: n={n_in_stratum}, events={events_in_stratum}")
        tertile_rows.append({
            'tertile': stratum_name,
            'n': n_in_stratum,
            'events': events_in_stratum,
            'crude_event_rate': events_in_stratum / n_in_stratum if n_in_stratum else np.nan,
        })

    print(f"\n📊 VALIDATION:")
    print(f"   Total events across strata: {total_events_across_strata}")
    print(f"   Global total events in this subset: {global_total_events}")

    # Check: Sum of events across strata should equal global total
    if total_events_across_strata != global_total_events:
        print(f"   ⚠️  Warning: Strata events ({total_events_across_strata}) != global events ({global_total_events})")
        print(f"      This may indicate some events in categories with missing bin assignment")
    else:
        print(f"   ✓ Event counts match!")

    unassigned = int(df_peak['peak_cat'].isna().sum())
    if unassigned:
        print(f"   ⚠️  {unassigned} rows fell outside every tertile bin — cut points and data disagree")

    # Persist the tertile table so figure legends / manuscript text can be
    # generated from data rather than transcribed.
    tertile_df = pd.DataFrame(tertile_rows)
    tertile_df.insert(0, 'tertile_basis', tertile_basis)
    tertile_df['subset_n'] = len(df_peak)
    tertile_df['subset_events'] = global_total_events
    tertile_df['cut_low_pct'] = bin_edges[1]
    tertile_df['cut_high_pct'] = bin_edges[2]
    tertile_path = output_dir / "peak_tail_tertile_table.csv"
    tertile_df.to_csv(tertile_path, index=False)
    print(f"\n💾 Saved tertile table to: {tertile_path}")

    # Sequential warm palette (low dysfunction -> dark red high dysfunction).
    try:
        from kcnh2_breakthrough.figures.style import TERTILE_COLORS_ORDERED  # type: ignore
        peak_palette = TERTILE_COLORS_ORDERED
    except Exception:
        peak_palette = ('#FEE08B', '#F46D43', '#A50026')

    km_n = int(len(df_peak))
    km_events = int(df_peak['had_event_on_bblockers'].sum())
    if tertile_basis == 'model_subset':
        subset_caption = (
            f"Adjusted-model subset: N = {km_n:,}, events = {km_events:,}.\n"
            "Same carriers as the multivariable Cox model (peak-tail, sex and QTc complete)."
        )
    else:
        subset_caption = (
            f"Peak-tail-available subset: N = {km_n:,}, events = {km_events:,}.\n"
            "The multivariable Cox model uses the smaller intersection that also requires sex and QTc."
        )

    plot_kaplan_meier_stratified(
        df=df_peak,
        strata_dict=strata,
        title='Event-free survival by peak-tail current dysfunction tertile',
        output_dir=output_dir,
        filename='km_stratified_kaplan-meier_by_peak_tail_dysfunction_tertiles_fixed.png',
        event_counter=event_counter,
        analysis_name='Peak_tail_dysfunction',
        palette=peak_palette,
        subset_caption=subset_caption,
    )


def analyze_proband_status(df: pd.DataFrame, output_dir: Path, event_counter: EventCounter):
    """
    Analyze by proband status.

    Uses generic prepare_km_data() helper to ensure proper filtering and event counting.
    """
    print("\n" + "=" * 80)
    print("PROBAND STATUS ANALYSIS")
    print("=" * 80)

    if 'proband' not in df.columns:
        print("   ⚠️  Proband data not available")
        return

    # Normalize proband values first
    df_temp = df.copy()
    df_temp['proband_status'] = df_temp['proband'].map(normalise_proband_label)

    # Use generic helper function to prepare data (no binning needed, already categorical)
    df_prob = prepare_km_data(
        df=df_temp,
        covariate_col='proband_status',
        bins=None  # No binning needed, already categorical
    )

    # Get total events for this subset
    global_total_events = int(df_prob['had_event_on_bblockers'].sum())

    # Create strata masks
    strata = {
        'Proband': df_prob['proband_status'] == 'Proband',
        'Non-proband': df_prob['proband_status'] == 'Non-proband'
    }

    # Compute events per stratum for validation
    print(f"\n📊 Computing events per stratum:")
    total_events_across_strata = 0
    for stratum_name, stratum_mask in strata.items():
        n_in_stratum = int(stratum_mask.sum())
        events_in_stratum = int(df_prob.loc[stratum_mask, 'had_event_on_bblockers'].sum())
        total_events_across_strata += events_in_stratum
        print(f"   {stratum_name}: n={n_in_stratum}, events={events_in_stratum}")

    print(f"\n📊 VALIDATION:")
    print(f"   Total events across strata: {total_events_across_strata}")
    print(f"   Global total events in this subset: {global_total_events}")

    # Check: Sum of events across strata should equal global total
    if total_events_across_strata != global_total_events:
        print(f"   ⚠️  Warning: Strata events ({total_events_across_strata}) != global events ({global_total_events})")
        print(f"      This may indicate some events in categories with missing bin assignment")
    else:
        print(f"   ✓ Event counts match!")

    plot_kaplan_meier_stratified(
        df=df_prob,
        strata_dict=strata,
        title='Kaplan-Meier by Proband Status',
        output_dir=output_dir,
        filename='km_stratified_kaplan-meier_by_proband_status_fixed.png',
        event_counter=event_counter,
        analysis_name='Proband_status'
    )


def analyze_lqt2_penetrance(df: pd.DataFrame, output_dir: Path, event_counter: EventCounter):
    """
    Analyze by LQT2 penetrance adjusted score bins.

    Uses generic prepare_km_data() helper to ensure proper filtering and event counting.
    """
    print("\n" + "=" * 80)
    print("LQT2 PENETRANCE ANALYSIS")
    print("=" * 80)

    # Use raw 0-1 penetrance for KM stratification (LQT2_penetrance_adj has been
    # rescaled to per-10-pp for the Cox fit; raw preserved in LQT2_penetrance_adj_raw).
    pen_src = 'LQT2_penetrance_adj_raw' if 'LQT2_penetrance_adj_raw' in df.columns else 'LQT2_penetrance_adj'
    if pen_src not in df.columns:
        print("   ⚠️  LQT2 penetrance data not available")
        return

    # Tertile construction (corrected in the v2 audit, same defects as the
    # peak-tail tertiles):
    #   1. quantiles were taken over every row carrying a penetrance value,
    #      including rows dropped before plotting for missing or non-positive
    #      follow-up, so the boundaries described a different population than
    #      the curves; and
    #   2. those right-closed quantile edges were applied with
    #      pd.cut(right=False), relocating carriers sitting exactly on a
    #      boundary. Penetrance is a variant-level estimate and tied across
    #      carriers of the same variant, so this moves them in blocks.
    # quantile(0.33)/quantile(0.67) have also been replaced by true tertiles.
    print("\n🔍 Determining LQT2 penetrance distribution...")
    basis_cols = ['duration_bblock_to_event_censoring', 'had_event_on_bblockers', pen_src]
    pen_basis = df[basis_cols].dropna()
    pen_basis = pen_basis[pen_basis['duration_bblock_to_event_censoring'] > 0]
    penetrance_data = pen_basis[pen_src]
    if len(penetrance_data) == 0:
        print("   ⚠️  No valid LQT2 penetrance data")
        return

    print(f"   Rows defining the tertile cut points: {len(penetrance_data)} "
          f"(events {int(pen_basis['had_event_on_bblockers'].sum())})")

    _, pen_edges = pd.qcut(penetrance_data, q=3, retbins=True, duplicates='drop')
    if len(pen_edges) < 4:
        print(f"   ⚠️  Penetrance values too tied to form three tertiles (edges={pen_edges}); skipping")
        return

    q33, q67 = pen_edges[1], pen_edges[2]
    print(f"   33rd percentile: {q33:.3f}")
    print(f"   67th percentile: {q67:.3f}")

    # Right-closed bins, matching the convention qcut derived the edges under.
    penetrance_bins = {
        'bins': [np.nextafter(pen_edges[0], -np.inf), q33, q67, pen_edges[3]],
        'labels': [f'Low (<={q33:.2f})', f'Medium ({q33:.2f}-{q67:.2f})', f'High (>{q67:.2f})'],
        'right': True,
        'include_lowest': True
    }

    df_pen = prepare_km_data(
        df=df.loc[pen_basis.index],
        covariate_col=pen_src,
        bins=penetrance_bins,
        category_col_name='penetrance_cat'
    )

    # Get total events for this subset
    global_total_events = int(df_pen['had_event_on_bblockers'].sum())

    # Create strata masks
    strata = {
        penetrance_bins['labels'][0]: df_pen['penetrance_cat'] == penetrance_bins['labels'][0],
        penetrance_bins['labels'][1]: df_pen['penetrance_cat'] == penetrance_bins['labels'][1],
        penetrance_bins['labels'][2]: df_pen['penetrance_cat'] == penetrance_bins['labels'][2]
    }

    # Compute events per stratum for validation
    print(f"\n📊 Computing events per stratum:")
    total_events_across_strata = 0
    for stratum_name, stratum_mask in strata.items():
        n_in_stratum = int(stratum_mask.sum())
        events_in_stratum = int(df_pen.loc[stratum_mask, 'had_event_on_bblockers'].sum())
        total_events_across_strata += events_in_stratum
        print(f"   {stratum_name}: n={n_in_stratum}, events={events_in_stratum}")

    print(f"\n📊 VALIDATION:")
    print(f"   Total events across strata: {total_events_across_strata}")
    print(f"   Global total events in this subset: {global_total_events}")

    # Check: Sum of events across strata should equal global total
    if total_events_across_strata != global_total_events:
        print(f"   ⚠️  Warning: Strata events ({total_events_across_strata}) != global events ({global_total_events})")
        print(f"      This may indicate some events in categories with missing bin assignment")
    else:
        print(f"   ✓ Event counts match!")

    plot_kaplan_meier_stratified(
        df=df_pen,
        strata_dict=strata,
        title='Kaplan-Meier by LQT2 Penetrance (Low, Medium, High)',
        output_dir=output_dir,
        filename='km_stratified_kaplan-meier_by_lqt2_penetrance_fixed.png',
        event_counter=event_counter,
        analysis_name='LQT2_penetrance'
    )


def plot_overall_survival(
    df: pd.DataFrame,
    model: CoxPHFitter,
    covariates: List[str],
    output_dir: Path,
    filename: str = "overall_survival_curve_fixed.png"
):
    """Plot overall KM curve with Royston-Parmar overlay, truncated at max follow-up."""
    print("\n" + "=" * 80)
    print("OVERALL SURVIVAL CURVE")
    print("=" * 80)

    # Prepare data
    required_cols = ['duration_bblock_to_event_censoring', 'had_event_on_bblockers'] + covariates
    plot_data = df[required_cols].dropna()
    plot_data = plot_data[plot_data['duration_bblock_to_event_censoring'] > 0]

    n = len(plot_data)
    events = int(plot_data['had_event_on_bblockers'].sum())
    max_time = plot_data['duration_bblock_to_event_censoring'].max()

    print(f"\n📊 Overall cohort:")
    print(f"   N: {n}")
    print(f"   Events: {events} ({100*events/n:.1f}%)")
    print(f"   Max follow-up: {max_time:.2f} years")

    fig, ax = plt.subplots(figsize=(12, 8))

    # Fit and plot KM
    kmf = KaplanMeierFitter()
    label = format_legend_label('Kaplan-Meier', n, events)

    kmf.fit(
        durations=plot_data['duration_bblock_to_event_censoring'],
        event_observed=plot_data['had_event_on_bblockers'],
        label=label
    )

    kmf.plot_survival_function(
        ax=ax,
        ci_show=True,
        linewidth=3,
        color='steelblue',
        alpha=0.8,
        show_censors=True,
        censor_styles={'ms': 8, 'marker': '+'}
    )

    # Overlay model prediction at median covariates (TRUNCATED)
    if model is not None and ROYSTON_PARMAR_AVAILABLE:
        try:
            # Get median covariate values
            median_covs = plot_data[covariates].median().to_dict()
            pred_df = pd.DataFrame([median_covs])

            # Predict survival function
            surv_func = model.predict_survival_function(pred_df)

            # TRUNCATE at max observed time
            surv_func_truncated = surv_func[surv_func.index <= max_time]

            ax.plot(
                surv_func_truncated.index,
                surv_func_truncated.iloc[:, 0],
                linewidth=2.5,
                color='darkorange',
                linestyle='--',
                label='Cox model (median covariates)',
                alpha=0.9
            )

            # Print predicted survival at key timepoints
            print("\nPredicted event-free survival (at median covariates):")
            for t in [5, 10, 15, 20]:
                if t <= max_time:
                    try:
                        # Find closest time point
                        closest_idx = np.argmin(np.abs(surv_func.index - t))
                        surv_t = surv_func.iloc[closest_idx, 0]
                        print(f"   {t} years: {100*surv_t:.1f}%")
                    except:
                        pass

        except Exception as e:
            print(f"   Could not overlay model prediction: {e}")

    # Format
    ax.set_xlabel('Time from Beta-Blocker Start (years)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Event-Free Survival', fontsize=12, fontweight='bold')
    ax.set_title(f'Overall Survival: Freedom from Breakthrough Events\n(n={n}, events={events})',
                 fontsize=14, fontweight='bold', pad=20)
    ax.legend(loc='best', frameon=True, shadow=True, fontsize=10)
    ax.grid(alpha=0.3)
    ax.set_ylim([0, 1.05])

    # Add at-risk table
    try:
        add_at_risk_counts(kmf, ax=ax, rows_to_show=['At risk'])
    except:
        pass

    plt.tight_layout()
    plot_path = output_dir / filename
    plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    print(f"\n💾 Saved overall survival to: {plot_path}")
    plt.close()


def generate_summary_report(
    df: pd.DataFrame,
    multivariable_model: Optional[CoxPHFitter],
    event_counter: EventCounter,
    output_dir: Path
):
    """Generate final text summary."""
    print("\n" + "=" * 80)
    print("FINAL SUMMARY")
    print("=" * 80)

    n = event_counter.global_n
    events = event_counter.global_events
    event_rate = 100 * events / n if n > 0 else 0

    summary = []
    summary.append("# Survival Analysis Summary\n")
    # Corrected in the v2 audit: the header used to print only the cleaned-cohort N above
    # hazard ratios fitted on a smaller complete-case subset, unqualified.
    summary.append(f"**Cleaned cohort:** N={n}, Events={events} ({event_rate:.1f}%)\n")
    if multivariable_model is not None:
        summary.append(
            f"**Multivariable model subset (complete cases):** N={len(multivariable_model.durations)}, "
            f"Events={int(multivariable_model.event_observed.sum())}\n"
        )

    # Multivariable model results
    if multivariable_model is not None:
        summary.append("\n## Multivariable Cox Model\n")

        for covariate in multivariable_model.summary.index:
            coef = multivariable_model.summary.loc[covariate, 'coef']
            se = multivariable_model.summary.loc[covariate, 'se(coef)']
            p = multivariable_model.summary.loc[covariate, 'p']

            hr = np.exp(coef)
            ci_lower = np.exp(coef - 1.96 * se)
            ci_upper = np.exp(coef + 1.96 * se)

            sig = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else ""))

            summary.append(
                f"- **{label_covariate(covariate)}:** "
                f"HR={hr:.2f} [{ci_lower:.2f}-{ci_upper:.2f}], "
                f"{format_p_label(p)} {sig}\n"
            )

    # Event counts by stratum
    summary.append("\n## Event Counts by Analysis\n")
    for analysis, strata in event_counter.stratum_counts.items():
        summary.append(f"\n### {analysis}\n")
        for stratum, counts in strata.items():
            summary.append(f"- {stratum}: n={counts['n']}, events={counts['events']}\n")

    # QTc direction check
    if 'qtc_original_ms' in df.columns and 'had_event_on_bblockers' in df.columns:
        events_df = df[df['had_event_on_bblockers'] == 1]
        no_events_df = df[df['had_event_on_bblockers'] == 0]

        qtc_events = events_df['qtc_original_ms'].dropna().mean()
        qtc_no_events = no_events_df['qtc_original_ms'].dropna().mean()

        summary.append(f"\n## QTc Direction Check\n")
        summary.append(f"- Mean QTc in events: {qtc_events:.1f} ms\n")
        summary.append(f"- Mean QTc in no events: {qtc_no_events:.1f} ms\n")

        if qtc_events > qtc_no_events:
            summary.append("- ✓ **Direction clinically consistent** (higher QTc → more events)\n")
        else:
            summary.append("- ⚠️ **WARNING:** Lower QTc in events (unexpected)\n")

    # Validation
    summary.append("\n## Validation\n")
    summary.append("- Event counting: First event per patient only\n")
    summary.append("- Time origin: Beta-blocker start\n")
    summary.append("- Events at time=0: Removed\n")
    summary.append("- Censoring: 1=event, 0=censored\n")
    summary.append("- QTc coding: Per 10ms increase\n")
    summary.append("- Sex coding: 0=Female, 1=Male\n")
    summary.append("- KM event totals: Validated (sum ≤ global total)\n")

    summary_text = "".join(summary)

    print("\n" + summary_text)

    # Save to file
    summary_path = output_dir / "ANALYSIS_SUMMARY_FIXED.md"
    with open(summary_path, 'w') as f:
        f.write(summary_text)
    print(f"\n💾 Saved summary to: {summary_path}")

    return summary_text


def main():
    """Step 03: merge the variant features into the release 2.2 cohort and write merged_survival_data_cleaned.csv with
    the original exploratory outputs (ANALYSIS_RULES.md, Assigning variant measurements to patients).
    """
    parser = argparse.ArgumentParser(
        description="FIXED survival analysis for KCNH2 breakthrough events"
    )
    parser.add_argument("--covariates", type=str, required=True, help="Path to merged_covariates.csv")
    parser.add_argument("--cohort", type=str, required=True, help="Path to combined cohort CSV")
    parser.add_argument("--output-dir", type=str, default="survival_analysis_fixed", help="Output directory")
    parser.add_argument("--additional-covariates", type=str, nargs="*",
                        default=["peak_tail"],
                        help="Additional covariates beyond sex and QTc for the headline multivariable model")
    parser.add_argument("--feature-covariates", type=str, nargs="*",
                        default=["traff_score", "peak_tail", "LQT2_penetrance_adj"],
                        help="Variant-level features to test in individual-feature models")
    parser.add_argument("--n-knots", type=int, default=2, help="Baseline knots for Royston-Parmar")

    args = parser.parse_args()

    # Create output directory
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    print("\n" + "=" * 80)
    print("KCNH2 BREAKTHROUGH EVENTS: FIXED SURVIVAL ANALYSIS")
    print("=" * 80)
    print(f"\nConfiguration:")
    print(f"  Covariates: {args.covariates}")
    print(f"  Cohort: {args.cohort}")
    print(f"  Output: {args.output_dir}")

    # Initialize event counter
    event_counter = EventCounter()

    # Load and merge data
    merged_df = load_and_merge_data(
        Path(args.covariates),
        Path(args.cohort),
        output_dir,
        event_counter
    )

    # GLOBAL SANITY CHECK: Print total events in full cleaned dataset
    print("\n" + "=" * 80)
    print("GLOBAL SANITY CHECK")
    print("=" * 80)
    global_total_events = int(merged_df['had_event_on_bblockers'].sum())
    global_total_patients = len(merged_df)
    print(f"✓ Total events in full cleaned dataset: {global_total_events}")
    print(f"✓ Total patients in full cleaned dataset: {global_total_patients}")
    print(f"✓ Event rate: {100*global_total_events/global_total_patients:.1f}%")
    print("=" * 80)
    print("\nNOTE: No KM analysis can report more events than this global total!")
    print("=" * 80)

    # Generate diagnostic table
    generate_diagnostic_table(merged_df, output_dir)

    # Define covariates
    base_covariates = ['sex_numeric', 'qtc_per_10ms']

    # Add additional covariates if available
    model_covariates = base_covariates.copy()
    for cov in args.additional_covariates:
        if cov in merged_df.columns:
            model_covariates.append(cov)
        else:
            print(f"⚠️  Covariate '{cov}' not found, skipping")

    print(f"\n📊 Final model covariates: {', '.join(model_covariates)}")
    generate_primary_inclusion_table(merged_df, model_covariates, output_dir)

    # Fit multivariable Cox model
    multivariable_model = fit_multivariable_cox(merged_df, model_covariates, output_dir)

    if multivariable_model is not None:
        # Save model summary
        summary_path = output_dir / "multivariable_cox_summary_fixed.csv"
        multivariable_model.summary.to_csv(summary_path)
        print(f"\n💾 Saved model summary to: {summary_path}")

        # Compute the model subset N and events so the forest-plot caption
        # is anchored to the same complete-case set the Cox fit used.
        _model_required = [
            'duration_bblock_to_event_censoring',
            'had_event_on_bblockers',
        ] + model_covariates
        _model_data = merged_df[_model_required].dropna().copy()
        _model_data = _model_data[_model_data['duration_bblock_to_event_censoring'] > 0]
        _n_subset = int(len(_model_data))
        _events_subset = int(_model_data['had_event_on_bblockers'].sum())

        plot_forest_plot_multivariable(
            multivariable_model,
            output_dir,
            n_subset=_n_subset,
            events_subset=_events_subset,
        )

    # Fit individual feature models
    features_to_test = [cov for cov in args.feature_covariates if cov in merged_df.columns]
    missing_feature_covariates = [cov for cov in args.feature_covariates if cov not in merged_df.columns]
    for cov in missing_feature_covariates:
        print(f"⚠️  Feature covariate '{cov}' not found, skipping")

    if len(features_to_test) > 0:
        individual_results = fit_individual_feature_models(
            merged_df,
            features_to_test,
            base_covariates,
            output_dir
        )

        # Forest plot for individual features
        if len(individual_results) > 0:
            plot_forest_plot_individual_features(individual_results, output_dir)
            common_results_path = output_dir / "individual_feature_models_common_subset.csv"
            if common_results_path.exists():
                common_results = pd.read_csv(common_results_path)
                plot_forest_plot_individual_features(
                    common_results,
                    output_dir,
                    filename="individual_features_common_subset_forest_plot_fixed.png",
                    title="Individual Feature Models: Common-Subset Hazard Ratios\n(Same patients; adjusted for Sex + QTc)",
                )

    # Overall survival curve
    plot_overall_survival(merged_df, multivariable_model, model_covariates, output_dir)

    # Stratified KM analyses
    analyze_qtc_categories(merged_df, output_dir, event_counter)
    analyze_peak_tail_dysfunction_categories(merged_df, output_dir, event_counter)
    analyze_proband_status(merged_df, output_dir, event_counter)
    analyze_lqt2_penetrance(merged_df, output_dir, event_counter)

    # Save event counter table
    event_counts_df = event_counter.to_dataframe()
    counts_path = output_dir / "event_counts_by_analysis_fixed.csv"
    event_counts_df.to_csv(counts_path, index=False)
    print(f"\n💾 Saved event counts to: {counts_path}")

    # Generate summary report
    generate_summary_report(merged_df, multivariable_model, event_counter, output_dir)

    print("\n" + "=" * 80)
    print("✅ FIXED ANALYSIS COMPLETE!")
    print("=" * 80)
    print(f"\nResults in: {output_dir}/")
    print("\nGenerated files:")
    print("  • merged_survival_data_cleaned.csv")
    print("  • diagnostic_covariate_means_by_event.csv")
    print("  • table1_primary_included_vs_excluded.csv")
    print("  • multivariable_cox_summary_fixed.csv")
    print("  • individual_feature_models_per_feature_subset.csv")
    print("  • individual_feature_models_common_subset.csv")
    print("  • individual_feature_models_comparison.csv (legacy common-subset filename)")
    print("  • forest_plot_hazard_ratios_fixed.png")
    print("  • individual_features_forest_plot_fixed.png")
    print("  • individual_features_common_subset_forest_plot_fixed.png")
    print("  • overall_survival_curve_fixed.png")
    print("  • km_stratified_*_fixed.png (multiple)")
    print("  • event_counts_by_analysis_fixed.csv")
    print("  • ph_test_*.csv (PH assumption tests)")
    print("  • ANALYSIS_SUMMARY_FIXED.md")

    return 0


if __name__ == "__main__":
    sys.exit(main())
