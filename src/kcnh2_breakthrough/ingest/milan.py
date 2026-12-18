"""Processing logic for the Italian KCNH2 cohort from Milan."""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

from ..harmonise import text as data_utils
from .base import CohortConfig, CohortProcessor


class MilanItalyCohortProcessor(CohortProcessor):
    """Processor for the Italian cohort hosted in Milan.
    
    This processor handles a single Excel file with the following columns:
    - ID
    - kcnh2_nucleotide_change
    - kcnh2_aminoacid_change
    - Age at diagnosis/yrs
    - Age at BB (beta blocker start)
    - Age at first CE on BB (cardiac event on beta blockers)
    - CE on BB (cardiac events on beta blockers)
    - Basal QTc
    - QTc on BB
    - etc.
    """

    def __init__(
        self,
        base_dir: Path,
        *,
        revised_filename: save_processed,
        original_filename: Optional[save_processed] = None,
        output_subdir: save_processed = "processed",
        revised_sheet: save_processed | _standardize_columns = "Foglio1",
        original_sheet: save_processed | _standardize_columns = "KCNH2 Variant Carrier List",
        original_skiprows: _standardize_columns = 0,
    ) -> None:
        paths = data_utils.DataPaths.from_base(base_dir, output_subdir=output_subdir)
        # For Italy Milan, we only have one file (not separate revised/original)
        # Use revised_filename as the main data file
        config = CohortConfig(
            name="italy_milan",
            revised_file=paths.base_dir / revised_filename,
            original_file=None,  # No separate original file for Italy
            revised_sheet=revised_sheet,
            original_sheet=original_sheet,
            original_skiprows=original_skiprows,
        )
        super().__init__(config)
        self.paths = paths

    def process(self) -> pd.DataFrame:
        # Load the single data file
        """Read the Italian workbook and return one standardised row per carrier."""
        df = self._load_revised()
        
        # Standardize column names (already done by load_excel in base class)
        # Map Italy-specific columns to standard names
        df = self._standardize_columns(df)
        
        # Convert protein format
        if "protein" in df.columns:
            df["protein"] = df["protein"].apply(data_utils.convert_protein_format)
        
        # Extract numeric ages
        df["age_diag_num"] = df["age_at_diagnosis"].apply(data_utils.extract_age_years)
        df["age_bb_start_num"] = df["age_at_bb"].apply(data_utils.extract_age_years)
        df["age_event_bblock_num"] = df["age_at_first_ce_on_bb"].apply(data_utils.extract_age_years)
        
        # Calculate duration from BB start to first event on BB
        df["duration_bblock_to_event"] = (
            df["age_event_bblock_num"] - df["age_bb_start_num"]
        )
        df["duration_bblock_to_event"] = data_utils.ensure_non_negative(
            df["duration_bblock_to_event"]
        )
        
        # Convert events to binary (0/1)
        df["events_on_b_blockers"] = data_utils.convert_to_binary_events(
            df.get("ce_on_bb", pd.Series(dtype=object))
        )
        
        # Drop rows that are all NaN
        df = df.dropna(how="all")
        
        # Remove invalid durations
        df = df[self._valid_duration_mask(df)]
        
        # Standardize QTc columns
        df = self._standardize_qtc(df)
        
        df = self._calculate_age_event_or_followup_bblockers(df)
        return df

    def _standardize_columns(self, df: pd.DataFrame) -> pd.DataFrame:
        """Map Italy-specific column names to standard names."""
        # The columns after load_excel will be cleaned (lowercase, underscores)
        # Original: "Age at diagnosis/yrs" -> "age_at_diagnosis_yrs"
        # Original: "Age at BB" -> "age_at_bb"
        # Original: "CE on BB" -> "ce_on_bb"
        # Original: "Age at first CE on BB" -> "age_at_first_ce_on_bb"
        
        column_map = {
            "id": "id",
            "kcnh2_nucleotide_change": "nucleotide",
            "kcnh2_aminoacid_change": "protein",
            "proband_family_member": "proband_status",
            "sex": "sex",
            "age_at_diagnosis_yrs": "age_at_diagnosis",
            "basal_qtc": "qtc_baseline",
            "cardiac_event_at_any_time": "cardiac_event_any",
            "age_at_first_ce": "age_at_first_event",
            "type_of_first_ce": "type_first_event",
            "age_at_bb": "age_at_bb",
            "age_at_bb_stop": "age_at_bb_stop",
            "ce_on_bb": "ce_on_bb",
            "age_at_first_ce_on_bb": "age_at_first_ce_on_bb",
            "type_of_ce_on_bb": "type_event_on_bb",
            "type_of_bb_at_ce": "bblocker_type_at_event",
            "qtc_at_ce": "qtc_at_event",
            "qtc_on_bb": "qtc_on_bb",
            "icd": "icd_placed",
            "age_at_icd": "age_at_icd",
            "lcsd": "lcsd",
            "age_at_lcsd": "age_at_lcsd",
            "age_at_last_fu": "age_at_last_fu",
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
        # Priority: QTc on BB > Basal QTc > QTc at event
        qtc_sources = ["qtc_on_bb", "qtc_baseline", "qtc_at_event"]
        qtc = pd.Series(np.nan, index=df.index, dtype="float")
        
        for col in qtc_sources:
            if col in df.columns:
                qtc = qtc.fillna(pd.to_numeric(df[col], errors="coerce"))
        
        df["QTc"] = qtc
        
        # Also preserve individual QTc measurements with standard names
        qtc_rename = {
            "qtc_baseline": "QTbaseline",
            "qtc_on_bb": "QTonBB",
            "qtc_at_event": "QTatEvent",
        }
        
        for old, new in qtc_rename.items():
            if old in df.columns and old != new:
                df[new] = pd.to_numeric(df[old], errors="coerce")
        
        return df

    def save_processed(self, df: pd.DataFrame, *, timestamp: Optional[save_processed] = None) -> Path:
        """Write the processed Italian table to the output folder."""
        return self.save(df, self.paths.output_dir, timestamp=timestamp)

    def _calculate_age_event_or_followup_bblockers(self, df: pd.DataFrame) -> pd.DataFrame:
        """Calculate age at event or followup for patients on beta blockers.
        
        Logic:
        - If had_event_on_bblockers = 1: use age at first event on bblockers
        - If had_event_on_bblockers = 0: use age at last followup
        - Only fill if age_event_or_followup_bblockers is not already defined
        """
        from kcnh2_breakthrough.harmonise import text as data_utils
        
        # Initialize column if it doesn't exist
        if "age_event_or_followup_bblockers" not in df.columns:
            df["age_event_or_followup_bblockers"] = np.nan
        
        # Determine the had_event indicator column name
        event_col = None
        if "had_event_on_bblockers" in df.columns:
            event_col = "had_event_on_bblockers"
        elif "events_on_b_blockers" in df.columns:
            event_col = "events_on_b_blockers"
        
        if event_col is None:
            return df
        
        for idx in df.index:
            # Skip if already defined
            if pd.notna(df.loc[idx, "age_event_or_followup_bblockers"]):
                continue
            
            had_event = df.loc[idx, event_col]
            
            if pd.isna(had_event) or had_event == 0:
                # No event - use age at last followup
                # For Italy, look for last follow-up age column
                if "age_at_last_fu" in df.columns:
                    last_fu_age = data_utils.extract_age_years(df.loc[idx, "age_at_last_fu"])
                    if pd.notna(last_fu_age):
                        df.loc[idx, "age_event_or_followup_bblockers"] = last_fu_age
            elif had_event == 1:
                # Had event - use age_event_bblock_num if calculated
                if "age_event_bblock_num" in df.columns:
                    event_age = df.loc[idx, "age_event_bblock_num"]
                    if pd.notna(event_age):
                        df.loc[idx, "age_event_or_followup_bblockers"] = event_age

        return df
