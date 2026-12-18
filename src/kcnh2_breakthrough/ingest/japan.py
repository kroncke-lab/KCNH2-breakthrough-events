"""Processing logic for the Japanese KCNH2 cohort."""
from __future__ import annotations

from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Optional

import numpy as np
import pandas as pd

from ..harmonise import text as data_utils
from .base import CohortConfig, CohortProcessor


COLLABORATION_SHEET = "KCNH2_Collaboration_Data"
# File names of the two collaboration-template returns come from the private input configuration
# (keys japan_return_march / japan_return_november); MARCH_WORKBOOK and NOVEMBER_WORKBOOK resolve on first use.
_WORKBOOK_KEYS = {"MARCH_WORKBOOK": "japan_return_march", "NOVEMBER_WORKBOOK": "japan_return_november"}


def __getattr__(name):
    if name in _WORKBOOK_KEYS:
        from .. import inputs

        return inputs.name(_WORKBOOK_KEYS[name])
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


class JapanCohortProcessor(CohortProcessor):
    """Processor for the Japanese cohort.
    
    This processor handles both legacy Japan workbooks and the 2026
    collaboration-template workbook with explicit post-beta-blocker fields.
    """

    def __init__(
        self,
        base_dir: Path,
        *,
        revised_filename: str,
        original_filename: Optional[str] = None,
        output_subdir: str = "processed",
        revised_sheet: str | int | None = None,
        original_sheet: str | int = "KCNH2 Variant Carrier List",
        original_skiprows: int = 0,
    ) -> None:
        paths = data_utils.DataPaths.from_base(base_dir, output_subdir=output_subdir)
        if revised_sheet is None:
            collaboration = Path(revised_filename).name in (__getattr__("MARCH_WORKBOOK"), __getattr__("NOVEMBER_WORKBOOK"))
            revised_sheet = COLLABORATION_SHEET if collaboration else "KCNH2_Carrier_Data"
        # For Japan, we only have one file (not separate revised/original)
        # Use revised_filename as the main data file
        config = CohortConfig(
            name="japan",
            revised_file=paths.base_dir / revised_filename,
            original_file=None,  # No separate original file for Japan
            revised_sheet=revised_sheet,
            original_sheet=original_sheet,
            original_skiprows=original_skiprows,
        )
        super().__init__(config)
        self.paths = paths

    def process(self) -> pd.DataFrame:
        # Load the single data file
        """Read a Japanese return and return one standardised row per record."""
        df = self._load_revised()
        
        # Standardize column names
        df = self._standardize_columns(df)
        if self.config.revised_sheet == COLLABORATION_SHEET:
            keys = df[["center_study", "id"]]
            if keys.isna().any().any() or keys.duplicated().any():
                raise ValueError("Missing or repeated Japan center and study ID")
            df["source_excel_row"] = df.index + 2
        
        # Convert protein format
        if "protein" in df.columns:
            df["protein"] = df["protein"].apply(data_utils.convert_protein_format)
        
        # Extract numeric ages. Use extract_first_numeric for beta-blocker
        # start and event ages to handle complex formats like '<11>?>24-26>?'.
        df["age_diag_num"] = df["age_at_diagnosis"].apply(data_utils.extract_age_years)
        df["age_bb_start_num"] = df["age_at_start_of_beta_blocker"].apply(
            data_utils.extract_first_numeric
        )
        
        # Calculate event detection on beta blockers (this replaces the simple extraction)
        df = self._calculate_events_on_bblockers(df)
        
        # Calculate duration from BB start to first event on BB
        df["duration_bblock_to_event"] = (
            df["age_event_bblock_num"] - df["age_bb_start_num"]
        )
        df["duration_bblock_to_event"] = data_utils.ensure_non_negative(
            df["duration_bblock_to_event"]
        )
        
        # Drop rows that are all NaN
        df = df.dropna(how="all")
        
        # Remove invalid durations
        df = df[self._valid_duration_mask(df)]
        
        # Standardize QTc columns
        df = self._standardize_qtc(df)
        
        return df

    def _calculate_events_on_bblockers(self, df: pd.DataFrame) -> pd.DataFrame:
        """Calculate if patient had events on beta blockers and age at first event.

        Logic:
        - Extract ages for 1st, 2nd, 3rd, 4th events
        - Find if any event age > age at beta-blocker start
        - If yes: events_on_b_blockers = 1, age_event_bblock_num = that event age
        - If no: events_on_b_blockers = 0, age_event_bblock_num = age at last follow-up
        """
        # Prefer explicit post-beta-blocker event columns from the 2026
        # collaboration template. Fall back to legacy event ages by comparing
        # against beta-blocker start age.
        post_bb_event_cols = [
            "age_at_1st_event_post_bb",
            "age_at_appropriate_icd_shock",
        ]
        legacy_event_cols = [
            "age_at_1st_event",
            "age_at_2nd_event",
            "age_at_3rd_event",
            "age_at_4th_event",
        ]

        # Initialize result columns
        df["age_event_bblock_num"] = np.nan
        df["events_on_b_blockers"] = 0

        for idx in df.index:
            bb_start_age = df.loc[idx, "age_bb_start_num"]

            # Skip if no beta-blocker start age
            if pd.isna(bb_start_age):
                continue

            # First use columns already defined as post-beta-blocker events.
            first_event_after_bb = None
            for event_col in post_bb_event_cols:
                if event_col not in df.columns:
                    continue
                event_age = data_utils.extract_first_numeric(df.loc[idx, event_col])
                if pd.notna(event_age):
                    if first_event_after_bb is None or event_age < first_event_after_bb:
                        first_event_after_bb = event_age

            # Then fall back to legacy event ages if no explicit post-BB
            # event was present.
            if first_event_after_bb is None:
                for event_col in legacy_event_cols:
                    if event_col not in df.columns:
                        continue

                    event_age = data_utils.extract_first_numeric(df.loc[idx, event_col])

                    # If event occurred after BB start
                    if pd.notna(event_age) and event_age > bb_start_age:
                        if first_event_after_bb is None or event_age < first_event_after_bb:
                            first_event_after_bb = event_age

            # Set results based on whether event was found
            if first_event_after_bb is not None:
                # Had event on beta blockers
                df.loc[idx, "age_event_bblock_num"] = first_event_after_bb
                df.loc[idx, "events_on_b_blockers"] = 1
            else:
                # No event on beta blockers - use age at last follow-up
                if "age_at_last_fu" in df.columns:
                    last_fu_age = data_utils.extract_first_numeric(df.loc[idx, "age_at_last_fu"])
                    if pd.notna(last_fu_age):
                        df.loc[idx, "age_event_bblock_num"] = last_fu_age
                df.loc[idx, "events_on_b_blockers"] = 0

        return df

    def _standardize_columns(self, df: pd.DataFrame) -> pd.DataFrame:
        """Map Japan-specific column names to standard names."""
        # After load_excel, columns are cleaned (lowercase, underscores)
        # Original: "Study_ID" -> "study_id"
        # Original: "Age at diagnosis" -> "age_at_diagnosis"
        # Original: "Age at start of beta-blocker" -> "age_at_start_of_beta_blocker"

        column_map = {
            "study_id": "id",
            "dna_id_in_sums_database": "dna_id",
            "family_id_in_sums_database": "family_id",
            "lqt2_cohort_t_aizawa": "lqt2_cohort",
            "center_study_name": "center_study",
            "variant": "variant",
            "nucleotide": "nucleotide",
            "wt_aa": "wt_aa",
            "residue_number": "residue_number",
            "mutation": "mutation_short",
            "mutation_1": "mutation_alt",
            "protein": "protein",
            "clinical_lqts_diagnosis": "clinical_diagnosis",
            "proband": "proband",
            "age_at_diagnosis": "age_at_diagnosis",
            "age_at_genetic_testing": "age_at_genetic_testing",
            "sex_male_1": "sex",
            "icd_placed_yes_1": "icd_placed",
            "icd_placed": "icd_placed",
            "baseline_qtc": "qtc_baseline",
            "qtc_baseline_pre_bb": "qtc_baseline",
            "qtc_on_beta_blocker": "qtc_on_beta_blocker",
            "false_events_yes_1_yellow_means_inconsistent_results": "events_false",
            "true_events_yes_1_lqt2_cohort_t_aizawa": "events_true",
            "age_at_event": "age_at_event",
            "age_at_last_follow_up_current_age": "age_at_last_fu",
            "age_at_last_follow_up": "age_at_last_fu",
            "birth_date": "birth_date",
            "date_at_lae_event_under_bb": "date_lae",
            "date_at_syncope_event_under_bb": "date_syncope",
            "age_at_1st_event_green_color_means_several_events_occurred_during_the_periods": "age_at_1st_event",
            "age_at_1st_event_post_bb": "age_at_1st_event_post_bb",
            "1st_event_type": "event_type_1st",
            "age_at_2nd_event": "age_at_2nd_event",
            "2nd_event_type": "event_type_2nd",
            "age_at_3rd_event": "age_at_3rd_event",
            "3rd_event_type": "event_type_3rd",
            "age_at_4th_event": "age_at_4th_event",
            "4th_event_type": "event_type_4th",
            "bb_yes_1": "beta_blocker_used",
            "age_at_start_of_beta_blocker": "age_at_start_of_beta_blocker",
            "age_at_bb_start": "age_at_start_of_beta_blocker",
            "34_5_1d": "registry_bb_start_age",
            "duration_of_beta_blocker_use": "duration_beta_blocker",
            "beta_blocker_name": "beta_blocker_name",
            "age_at_appropriate_icd_shock": "age_at_appropriate_icd_shock",
        }

        # Rename columns that exist
        rename_dict = {old: new for old, new in column_map.items() if old in df.columns}
        df = df.rename(columns=rename_dict)

        return df

    def _valid_duration_mask(self, df: pd.DataFrame) -> pd.Series:
        """Return mask for valid duration values (>= 0 or NaN)."""
        if "duration_bblock_to_event" not in df.columns:
            return pd.Series(True, index=df.index)
        return df["duration_bblock_to_event"].isna() | (df["duration_bblock_to_event"] >= 0)

    def _standardize_qtc(self, df: pd.DataFrame) -> pd.DataFrame:
        """Create standardized QTc column from available QTc measurements."""
        # For the collaboration-template update, QTc on beta blocker is the
        # preferred clinical covariate. Legacy workbooks only have baseline.
        qtc_sources = ["qtc_on_beta_blocker", "qtc_baseline"]
        qtc = pd.Series(np.nan, index=df.index, dtype="float")
        
        for col in qtc_sources:
            if col in df.columns:
                qtc = qtc.fillna(pd.to_numeric(df[col], errors="coerce"))
        
        df["QTc"] = qtc
        
        # Preserve individual QTc measurements with standard names
        if "qtc_baseline" in df.columns:
            df["QTbaseline"] = pd.to_numeric(df["qtc_baseline"], errors="coerce")
        if "qtc_on_beta_blocker" in df.columns:
            df["QTc_on_BB"] = pd.to_numeric(df["qtc_on_beta_blocker"], errors="coerce")
        
        return df

    def save_processed(self, df: pd.DataFrame, *, timestamp: Optional[str] = None) -> Path:
        """Write the processed Japanese table to the output folder in one atomic step."""
        with TemporaryDirectory(dir=self.paths.output_dir) as tmp:
            staged = self.save(df, Path(tmp), timestamp=timestamp)
            return staged.replace(self.paths.output_dir / staged.name)
