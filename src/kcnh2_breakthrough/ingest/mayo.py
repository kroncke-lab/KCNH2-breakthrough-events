"""Processing utilities for the Mayo Clinic (USA) cohort."""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

from ..harmonise import text as data_utils
from .base import CohortConfig, CohortProcessor
from kcnh2_breakthrough.config import DAYS_PER_YEAR


class USAMayoCohortProcessor(CohortProcessor):
    """Lightweight processor mirroring the structure of the R scripts.

    The Mayo Clinic workbook uses the same revised/original layout as the other
    cohorts. The Python port intentionally keeps the transformation steps
    minimal—loading the revised sheet, optionally merging with the original
    carrier list, and returning the combined dataframe. Cohort-specific cleaning
    rules can be layered in by extending :meth:`process`.
    """

    def __init__(
        self,
        base_dir: Path,
        *,
        revised_filename: str,
        original_filename: Optional[str] = None,
        output_subdir: str = "processed",
        revised_sheet: str | int = "Revised List",
        original_sheet: str | int = "KCNH2 Variant Carrier List",
        original_skiprows: int = 0,
    ) -> None:
        paths = data_utils.DataPaths.from_base(base_dir, output_subdir=output_subdir)
        original_path = paths.base_dir / original_filename if original_filename else None
        config = CohortConfig(
            name="usa_mayo",
            revised_file=paths.base_dir / revised_filename,
            original_file=original_path,
            revised_sheet=revised_sheet,
            original_sheet=original_sheet,
            original_skiprows=original_skiprows,
        )
        super().__init__(config)
        self.paths = paths

    def process(self) -> pd.DataFrame:
        """Read the USA workbook and return one standardised row per carrier."""
        revised = self._load_revised()
        original = self._load_original()
        combined = self._merge_revised_original(revised, original)

        combined = self._standardise_special_cases(combined)

        # Calculate variant_id from the amino-acid field paired to the KCNH2
        # gene slot. Some Mayo rows carry non-KCNH2 variants in earlier slots.
        combined = self._calculate_variant_id(combined)
        

        combined["age_diag_num"] = combined.get("age_at_diagnosis_rev", combined.get("age_at_diagnosis", pd.Series(dtype=object))).apply(data_utils.extract_age_years)
        
        age_event_col = combined.get("age_a_first_event_on_b_blockers_rev",
                                     combined.get("age_a_first_event_on_b_blockers", pd.Series(dtype=object)))
        combined["age_event_bblock_num"] = age_event_col.apply(data_utils.extract_age_years)
        
        # Calculate age_event_or_followup_bblockers using event dates
        combined = self._calculate_age_event_or_followup_bblockers(combined)
        
        combined["duration_bblock_to_event"] = (
            combined["age_event_bblock_num"] - combined["age_diag_num"]
        )
        combined["duration_bblock_to_event"] = data_utils.ensure_non_negative(
            combined["duration_bblock_to_event"]
        )

        # NOTE: events_on_b_blockers is set by _calculate_age_event_or_followup_bblockers
        # based on actual event dates, not here
        
        # Preserve beta blocker medication names
        combined = self._preserve_bblocker_names(combined)

        combined = combined.dropna(how="all")
        combined = combined[self._valid_duration_mask(combined)]

        combined = self._rename_qt_columns(combined)
        combined = self._derive_qtc(combined)

        return combined

    def save_processed(self, df: pd.DataFrame, *, timestamp: Optional[str] = None) -> Path:
        """Write the processed USA table to the output folder."""
        return self.save(df, self.paths.output_dir, timestamp=timestamp)

    def _standardise_special_cases(self, df: pd.DataFrame) -> pd.DataFrame:
        """Standardize special case values like 'birth' or 'at birth' to '0'."""
        if "age_at_diagnosis_rev" in df.columns:
            mask_birth = df["age_at_diagnosis_rev"].astype(str).str.lower().isin({"birth", "at birth"})
            df.loc[mask_birth, "age_at_diagnosis_rev"] = "0"
        if "age_a_first_event_on_b_blockers_rev" in df.columns:
            mask_birth = df["age_a_first_event_on_b_blockers_rev"].astype(str).str.lower().isin({"birth", "at birth"})
            df.loc[mask_birth, "age_a_first_event_on_b_blockers_rev"] = "0"
        return df

    def _valid_duration_mask(self, df: pd.DataFrame) -> pd.Series:
        """Return mask for valid duration values (>= 0 or NaN)."""
        if "duration_bblock_to_event" not in df.columns:
            return pd.Series(True, index=df.index)
        return df["duration_bblock_to_event"].isna() | (df["duration_bblock_to_event"] >= 0)

    def _rename_qt_columns(self, df: pd.DataFrame) -> pd.DataFrame:
        """Rename QT-related columns to standard names."""
        rename_map = {
            "placed": "ICDplaced",
            "min": "QTmin",
            "max": "QTmax",
            "baseline": "QTbaseline",
        }
        for old, new in rename_map.items():
            rev_col = f"{old}_rev"
            if rev_col in df.columns:
                df.rename(columns={rev_col: new}, inplace=True)
        return df

    def _derive_qtc(self, df: pd.DataFrame) -> pd.DataFrame:
        """Create standardized QTc column from available QTc measurements.

        Handles both old format (QTbaseline, QTmax, QTmin) and new format
        (1st_qtc, 2nd_qtc, etc.) from the raw Mayo data files.
        """
        qtc = pd.Series(np.nan, index=df.index, dtype="float")

        # Try new format first: 1st_qtc is the baseline measurement
        if "1st_qtc" in df.columns:
            qtc = qtc.fillna(pd.to_numeric(df["1st_qtc"], errors="coerce"))

        # Fall back to old format columns
        qtc_sources_old = ["QTbaseline", "QTmax", "QTmin"]
        for col in qtc_sources_old:
            if col in df.columns:
                qtc = qtc.fillna(pd.to_numeric(df[col], errors="coerce"))

        df["QTc"] = qtc
        return df

    def _preserve_bblocker_names(self, df: pd.DataFrame) -> pd.DataFrame:
        """Preserve beta blocker medication names and create a combined column.

        Handles both old format (name, name_1, name_2, name_3) and new format
        (first_treatment_name, 2nd_treatment_name, etc.) from raw Mayo data.
        """
        # New format column names (from raw Mayo files)
        bb_name_cols_new = [
            "first_treatment_name",
            "2nd_treatment_name",
            "3rd_treatment_name",
            "4th_treatment_name",
            "5th_treatment_name",
        ]

        # Old format column names
        bb_name_cols_old = ["name", "name_1", "name_2", "name_3"]

        # Check which format exists and use appropriate columns
        if any(col in df.columns for col in bb_name_cols_new):
            bb_name_cols = [col for col in bb_name_cols_new if col in df.columns]
        else:
            # Fall back to old format with _rev suffix check
            bb_name_cols = [
                col + "_rev" if col + "_rev" in df.columns else col
                for col in bb_name_cols_old
            ]
            bb_name_cols = [col for col in bb_name_cols if col in df.columns]

        bb_names = [df[col].fillna("") for col in bb_name_cols]

        if bb_names:
            combined = pd.concat(bb_names, axis=1)
            df["bblocker_names"] = combined.apply(
                lambda row: "; ".join(
                    str(value).strip()
                    for value in row
                    if str(value).strip()
                ),
                axis=1,
            )

        return df

    def _calculate_variant_id(self, df: pd.DataFrame) -> pd.DataFrame:
        """Calculate variant_id from the KCNH2 gene/amino-acid pair."""

        amino_acid_col = data_utils.select_amino_acid_for_gene(df, "KCNH2")

        fallback = df.get("protein", df.get("protein_rev", pd.Series(pd.NA, index=df.index)))
        amino_acid_col = amino_acid_col.fillna(fallback)

        df["protein"] = amino_acid_col.apply(data_utils.convert_protein_format)
        df["variant_id"] = df["protein"].replace("", pd.NA)

        return df

    def _calculate_age_event_or_followup_bblockers(self, df: pd.DataFrame) -> pd.DataFrame:
        """Calculate age at event or followup for patients on beta blockers.

        Logic:
        - Find first event date (1st_event_date, 2nd_event_date, etc.) that occurs
          STRICTLY AFTER first_treatment_start_date (not on the same day)
        - If such an event exists:
          * Set had_event_on_bblockers = 1
          * Calculate age using date_of_birth and that event date
          * Capture the event type from the corresponding type column
        - If no event after treatment start:
          * Set had_event_on_bblockers = 0
          * Calculate age at last followup using last_date_mayo_followup and date_of_birth

        Note: Events on the same day as treatment start are excluded because patients
        often start beta-blockers immediately after an event (the precipitating event),
        which should not be counted as a breakthrough event on therapy.
        """
        # Initialize columns
        if "age_event_or_followup_bblockers" not in df.columns:
            df["age_event_or_followup_bblockers"] = np.nan

        # Always recalculate had_event_on_bblockers based on actual event dates
        df["had_event_on_bblockers"] = 0

        # Initialize event type column
        df["event_type_on_bblockers"] = None

        # Parse dates
        dob = pd.to_datetime(df["date_of_birth"], errors="coerce")
        treatment_start = pd.to_datetime(
            df.get("first_treatment_start_date", pd.Series(dtype=object)), errors="coerce"
        )
        last_followup_date = pd.to_datetime(
            df.get("last_date_mayo_followup", pd.Series(dtype=object)), errors="coerce"
        )

        # Mapping of event date columns to their corresponding type columns
        # The type column names vary based on event number
        event_info = [
            ("1st_event_date", "1st_event_type_syncope_seizure_sca_tdp_vf"),
            ("2nd_event_date", "2nd_event_type_syncope_seizure_sca"),
            ("3rd_event_date", "3rd_event_type_syncope_seizure_sca"),
            ("4th_event_date", "4th_event_type_syncope_seizure_sca"),
            ("5th_event_date", "5th_event_type_syncope_seizure_sca"),
            ("6th_event_date", "6th_event_type_syncope_seizure_sca"),
        ]

        for idx in df.index:
            # Skip if no date of birth or treatment start date
            if pd.isna(dob.loc[idx]) or pd.isna(treatment_start.loc[idx]):
                continue

            # Find first event date after treatment start
            first_event_after_bb = None
            first_event_type = None

            for event_date_col, event_type_col in event_info:
                if event_date_col not in df.columns:
                    continue

                event_date = pd.to_datetime(df.loc[idx, event_date_col], errors="coerce")

                # Use strict inequality (>) to exclude events on same day as treatment start
                # (those are likely precipitating events, not breakthrough events)
                if pd.notna(event_date) and event_date > treatment_start.loc[idx]:
                    if first_event_after_bb is None or event_date < first_event_after_bb:
                        first_event_after_bb = event_date
                        # Get the event type if column exists
                        if event_type_col in df.columns:
                            first_event_type = df.loc[idx, event_type_col]

            if pd.notna(first_event_after_bb):
                # Had an event on beta blockers
                df.loc[idx, "had_event_on_bblockers"] = 1
                age_at_event = (first_event_after_bb - dob.loc[idx]).days / DAYS_PER_YEAR
                df.loc[idx, "age_event_or_followup_bblockers"] = round(age_at_event, 1)
                # Also update age_event_bblock_num for consistency
                df.loc[idx, "age_event_bblock_num"] = round(age_at_event, 1)
                # Store the event type
                df.loc[idx, "event_type_on_bblockers"] = first_event_type
            else:
                # No event on beta blockers - use last followup
                df.loc[idx, "had_event_on_bblockers"] = 0
                if pd.notna(last_followup_date.loc[idx]):
                    age_at_last_fu = (last_followup_date.loc[idx] - dob.loc[idx]).days / DAYS_PER_YEAR
                    df.loc[idx, "age_event_or_followup_bblockers"] = round(age_at_last_fu, 1)

        # Update events_on_b_blockers to match had_event_on_bblockers
        df["events_on_b_blockers"] = df["had_event_on_bblockers"]

        return df

    def harmonize_usa(self, df: pd.DataFrame) -> pd.DataFrame:
        """Harmonize USA Mayo cohort data to standard format."""
        harmonized = pd.DataFrame(index=df.index)
        
        # Core identifiers
        harmonized["cohort"] = "usa"
        
        raw_protein = data_utils.select_amino_acid_for_gene(df, "KCNH2")
        fallback_variant = df.get("variant_id", df.get("protein", df.get("protein_rev", pd.Series(pd.NA, index=df.index))))
        converted_variant = raw_protein.apply(data_utils.convert_protein_format).replace("", pd.NA)

        # Variant ID - prefer the KCNH2 gene/amino-acid pair when present.
        harmonized["variant_id"] = converted_variant.fillna(fallback_variant)
        
        # Demographics
        harmonized["sex"] = self._normalise_sex(df["sex"])
        
        # Calculate age at diagnosis from dates
        dob = pd.to_datetime(df["date_of_birth"], errors="coerce")
        diagnosis_date = pd.to_datetime(df["date_of_diagnosis"], errors="coerce")
        harmonized["age_diagnosis"] = ((diagnosis_date - dob).dt.days / DAYS_PER_YEAR).round(1)
        
        harmonized["age_first_event"] = None  # USA doesn't have general first event age
        
        # Calculate QTc on beta blockers: find first QTc measurement after treatment start
        treatment_start = pd.to_datetime(df["first_treatment_start_date"], errors="coerce")
        
        # Check each QTc date to find the first one after treatment start
        qtc_on_bb = pd.Series([None] * len(df), index=df.index)
        
        for i in df.index:
            if pd.isna(treatment_start.loc[i]):
                continue
                
            # Check all QTc measurements in order
            for qtc_num in ["1st", "2nd", "3rd", "4th", "5th", "6th", "7th"]:
                qtc_date_col = f"{qtc_num}_qtc_date"
                qtc_val_col = f"{qtc_num}_qtc"
                
                if qtc_date_col not in df.columns or qtc_val_col not in df.columns:
                    continue
                    
                qtc_date = pd.to_datetime(df.loc[i, qtc_date_col], errors="coerce")
                qtc_val = pd.to_numeric(df.loc[i, qtc_val_col], errors="coerce")
                
                if pd.notna(qtc_date) and pd.notna(qtc_val) and qtc_date >= treatment_start.loc[i]:
                    qtc_on_bb.loc[i] = qtc_val
                    break  # Use the first QTc after treatment start
        
        harmonized["qtc"] = qtc_on_bb
        
        # Beta blocker information
        harmonized["age_event_or_followup_bblockers"] = pd.to_numeric(
            df.get("age_event_or_followup_bblockers", df.get("age_event_bblock_num", pd.Series(dtype="float"))), 
            errors="coerce"
        )
        harmonized["duration_bblock_to_event"] = pd.to_numeric(
            df["duration_bblock_to_event"], errors="coerce"
        )
        harmonized["events_on_b_blockers"] = pd.to_numeric(
            df["events_on_b_blockers"], errors="coerce"
        )
        harmonized["bblocker_id"] = None
        harmonized["bblocker_name"] = df.get("first_treatment_name")
        
        # Calculate age at start of beta blocker
        if pd.notna(treatment_start).any():
            harmonized["bblocker_age_started"] = ((treatment_start - dob).dt.days / DAYS_PER_YEAR).round(1)
        else:
            harmonized["bblocker_age_started"] = None
            
        harmonized["bblocker_duration"] = None
        
        # Additional medications
        harmonized["med_2_name"] = df.get("2nd_treatment_name")
        harmonized["med_2_age_started"] = None
        harmonized["med_2_duration"] = None
        harmonized["med_3_name"] = df.get("3rd_treatment_name")
        harmonized["med_3_age_started"] = None
        harmonized["med_3_duration"] = None
        harmonized["med_4_name"] = df.get("4th_treatment_name")
        harmonized["med_4_age_started"] = None
        harmonized["med_4_duration"] = None
        
        # ICD information
        harmonized["icd_placed"] = None
        harmonized["age_at_icd_placement"] = None
        harmonized["appropriate_shocks"] = None
        
        # Clinical details
        harmonized["proband"] = df.get("proband_family")
        harmonized["asymptomatic_carrier"] = None
        harmonized["ventricular_tachycardia"] = None
        harmonized["syncopal_events"] = None
        harmonized["scd"] = None
        harmonized["total_events"] = None
        harmonized["events_per_year"] = None
        
        # QT measurements
        harmonized["qtc_min"] = None
        harmonized["qtc_max"] = None
        harmonized["qtc_baseline"] = pd.to_numeric(df.get("1st_qtc"), errors="coerce")
        
        # Study metadata
        harmonized["study_id"] = None
        harmonized["center_study_name"] = None
        
        # Variant details - Mayo source has no cDNA field.
        harmonized["nucleotide_orig"] = None
        harmonized["protein_orig"] = raw_protein.fillna(fallback_variant)
        harmonized["nucleotide_rev"] = None
        harmonized["protein_rev"] = harmonized["variant_id"]
        
        return harmonized[self.STANDARD_COLUMNS]
