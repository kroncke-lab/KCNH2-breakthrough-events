"""Processing logic for the French KCNH2 cohort."""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

from ..harmonise import text as data_utils
from .base import CohortConfig, CohortProcessor


class FranceCohortProcessor(CohortProcessor):
    """Processor for the French (Bichat/Paris) KCNH2 cohort.

    Supports two file formats:
    1. New reformatted format: Clean column names, QTc on BB available
       - Input key: bichat_reformatted (private input configuration)
    2. Legacy format: Complex structure with revised/original files
       - Input key: bichat_full_revised, with the original registry workbook (bichat_full_original)

    The processor auto-detects the format based on column names.
    """

    def __init__(
        self,
        base_dir: Path,
        *,
        revised_filename: str,
        original_filename: Optional[str] = None,
        output_subdir: str = "processed",
        revised_sheet: str | int = 0,  # Default to first sheet (works for both formats)
    ) -> None:
        paths = data_utils.DataPaths.from_base(base_dir, output_subdir=output_subdir)
        original_path = paths.base_dir / original_filename if original_filename else None
        config = CohortConfig(
            name="france",
            revised_file=paths.base_dir / revised_filename,
            original_file=original_path,
            revised_sheet=revised_sheet,
            original_skiprows=1,
        )
        super().__init__(config)
        self.paths = paths

    def process(self) -> pd.DataFrame:
        """Process the French cohort data."""
        df = self._load_revised()

        # Auto-detect format based on column names
        if self._is_new_format(df):
            return self._process_new_format(df)
        else:
            return self._process_legacy_format(df)

    def _is_new_format(self, df: pd.DataFrame) -> bool:
        """Detect if this is the new reformatted file format (2026).

        Note: Column names are normalized by load_excel to lowercase with underscores.
        """
        # Normalized column names from the new format
        new_format_columns = {"patient_id", "age_at_bb_start", "qtc_on_bb", "post_bb_event_occurred"}
        return len(new_format_columns & set(df.columns)) >= 3

    def _process_new_format(self, df: pd.DataFrame) -> pd.DataFrame:
        """Process the new reformatted France file (2026 format).

        Expected columns (already normalized by load_excel):
        - patient_id, location, variant_protein_id, cdna_id
        - age_at_diagnosis, age_at_bb_start, age_at_last_follow_up
        - duration_of_bb_years, post_bb_event_occurred, age_at_event_post_bb
        - bb_id, qt_interval, sex, number_of_icd_shocks_received
        - qtc_on_bb, proband, variant_id, qtc_was_imputed
        """
        # Column names are already normalized by load_excel
        # Map to standard internal names
        column_map = {
            "patient_id": "id",
            "variant_protein_id": "protein_orig",
            "cdna_id": "nucleotide_orig",
            "variant_id": "protein",  # Already in single-letter format like A561V
            "age_at_diagnosis": "age_at_diagnosis",
            "age_at_bb_start": "age_bb_start_num",
            "age_at_last_follow_up": "age_at_last_fu",
            "duration_of_bb_years": "duration_bb_years",
            "post_bb_event_occurred": "had_event_on_bblockers",
            "age_at_event_post_bb": "age_event_bblock_num",
            "bb_id": "bblocker_name",
            "qt_interval": "qtc_baseline",
            "qtc_on_bb": "qtc_on_bb",
            "sex": "sex",
            "proband": "proband",
            "number_of_icd_shocks_received": "icd_shocks",
            "qtc_was_imputed": "qtc_was_imputed",
            "location": "center_study_name",
        }

        # Rename columns that exist
        rename_dict = {old: new for old, new in column_map.items() if old in df.columns}
        df = df.rename(columns=rename_dict)

        # Convert protein format if needed (should already be clean like A561V)
        if "protein" in df.columns:
            df["protein"] = df["protein"].apply(data_utils.convert_protein_format)

        # Ensure numeric types for age columns
        for col in ["age_at_diagnosis", "age_bb_start_num", "age_at_last_fu",
                    "age_event_bblock_num", "duration_bb_years"]:
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors="coerce")

        # Convert event indicator to binary (handle various formats)
        if "had_event_on_bblockers" in df.columns:
            df["had_event_on_bblockers"] = df["had_event_on_bblockers"].apply(
                lambda x: 1 if str(x).strip().lower() in ["1", "yes", "y", "true"] else 0
            )
            df["events_on_b_blockers"] = df["had_event_on_bblockers"]

        # Derive QTc with priority: QTc on BB > baseline
        df = self._derive_qtc_new_format(df)

        # Calculate age_event_or_followup_bblockers
        df["age_event_or_followup_bblockers"] = np.where(
            df["had_event_on_bblockers"] == 1,
            df["age_event_bblock_num"],
            df["age_at_last_fu"]
        )

        # Calculate duration if not already present
        if "duration_bblock_to_event" not in df.columns:
            df["duration_bblock_to_event"] = (
                df["age_event_or_followup_bblockers"] - df["age_bb_start_num"]
            )

        # Use age at BB start as the diagnosis age for survival analysis
        # (time zero is BB start, not diagnosis)
        df["age_diag_num"] = df["age_bb_start_num"]

        # Drop rows that are all NaN
        df = df.dropna(how="all")

        # Remove invalid durations
        df = df[self._valid_duration_mask(df)]

        return df

    def _derive_qtc_new_format(self, df: pd.DataFrame) -> pd.DataFrame:
        """Derive QTc with priority: QTc on BB > baseline.

        This is the correct priority for survival analysis of breakthrough events,
        as we want QTc measured while on beta-blocker therapy.
        """
        qtc_on_bb = pd.to_numeric(df.get("qtc_on_bb"), errors="coerce")
        qtc_baseline = pd.to_numeric(df.get("qtc_baseline"), errors="coerce")

        # Priority: QTc on BB first, then baseline as fallback
        df["QTc"] = qtc_on_bb.fillna(qtc_baseline)

        # Store individual measurements for reference
        df["qtc_on_bb"] = qtc_on_bb
        df["qtc_baseline"] = qtc_baseline

        # Track which QTc source was used
        df["qtc_source"] = np.where(
            pd.notna(qtc_on_bb),
            "on_bb",
            np.where(pd.notna(qtc_baseline), "baseline", "missing")
        )

        return df

    # =========================================================================
    # Legacy format processing (2025 and earlier)
    # =========================================================================

    def _process_legacy_format(self, df: pd.DataFrame) -> pd.DataFrame:
        """Process the legacy France file format (2025 and earlier)."""
        # Fix the beta-blocker column split BEFORE merging
        df = self._fix_bblocker_column_split(df)

        original = self._load_original()
        combined = self._merge_revised_original(df, original)

        combined = self._standardise_special_cases(combined)
        combined["protein_rev"] = combined["protein_rev"].apply(data_utils.convert_protein_format)

        combined["age_diag_num"] = combined["age_at_diagnosis_rev"].apply(data_utils.extract_age_years)

        # Fix: Column only exists in revised, so it gets _rev suffix after merge
        # The β gets normalized away, so the column is 'age_a_first_event_on_blockers'
        age_event_col = combined.get("age_a_first_event_on_blockers_rev",
                                     combined.get("age_a_first_event_on_blockers", pd.Series(dtype=object)))
        combined["age_event_bblock_num"] = age_event_col.apply(data_utils.extract_age_years)

        combined["duration_bblock_to_event"] = (
            combined["age_event_bblock_num"] - combined["age_diag_num"]
        )
        combined["duration_bblock_to_event"] = data_utils.ensure_non_negative(
            combined["duration_bblock_to_event"]
        )
        combined["events_on_b_blockers"] = data_utils.convert_to_binary_events(
            combined.get("events_on_b_blockers_rev", combined.get("events_on_b_blockers", pd.Series(dtype=object)))
        )

        # Preserve beta blocker medication names from original dataset
        combined = self._preserve_bblocker_names(combined)

        combined = combined.dropna(how="all")
        combined = combined[self._valid_duration_mask(combined)]

        combined = self._rename_qt_columns(combined)
        combined = self._derive_qtc_legacy(combined)
        combined = self._calculate_age_event_or_followup_bblockers(combined)

        return combined

    def _fix_bblocker_column_split(self, df: pd.DataFrame) -> pd.DataFrame:
        """Fix the beta-blocker column that contains both event ages and followup ages.

        The 'Age a first event on β-blockers' column (normalized to 'age_a_first_event_on_blockers')
        has a special structure:
        - First section: ages at first event on beta-blockers (had_event_on_bblockers=1)
        - Separator row: contains the text 'Age at last followup (event free on β-blockers)'
        - Second section: ages at last followup on beta-blockers (had_event_on_bblockers=0)
        """
        # The β character gets normalized away, so the column is 'age_a_first_event_on_blockers'
        bb_col = 'age_a_first_event_on_blockers'

        # Find the separator row
        separator_idx = None
        if bb_col in df.columns:
            for idx in df.index:
                val = str(df.loc[idx, bb_col])
                if 'Age at last followup' in val or 'event free' in val:
                    separator_idx = idx
                    break

        if separator_idx is None:
            # No separator found, assume all values are consistent
            return df

        # Create new columns
        df['age_a_first_event_on_blockers_actual'] = pd.Series(dtype=object)
        df['age_at_last_fu_bblockers'] = pd.Series(dtype=object)
        df['had_event_on_bblockers'] = pd.Series(dtype='Int64')

        # Split the data
        for idx in df.index:
            if idx < separator_idx:
                # Before separator: these are event ages
                df.loc[idx, 'age_a_first_event_on_blockers_actual'] = df.loc[idx, bb_col]
                df.loc[idx, 'had_event_on_bblockers'] = 1
            elif idx == separator_idx:
                # The separator row itself - mark as NaN
                df.loc[idx, 'had_event_on_bblockers'] = pd.NA
            else:
                # After separator: these are follow-up ages
                df.loc[idx, 'age_at_last_fu_bblockers'] = df.loc[idx, bb_col]
                df.loc[idx, 'had_event_on_bblockers'] = 0

        # Replace the original column with the corrected one
        df[bb_col] = df['age_a_first_event_on_blockers_actual']
        df.drop(columns=['age_a_first_event_on_blockers_actual'], inplace=True)

        # Drop the separator row entirely as it's not real data
        if separator_idx is not None:
            df = df.drop(index=separator_idx)

        return df

    def _standardise_special_cases(self, df: pd.DataFrame) -> pd.DataFrame:
        if "age_at_diagnosis_rev" in df.columns:
            # Record-level source-value fixes come from the private registry (FRANCE_SOURCE_VALUE_FIX).
            from kcnh2_breakthrough.rules.record_corrections import tables
            for (record, field), value in tables().FRANCE_SOURCE_VALUE_FIX.items():
                if field in df.columns:
                    df.loc[df["id"] == record, field] = value
            mask_birth = df["age_at_diagnosis_rev"].astype(str).str.lower().isin({"birth", "at birth"})
            df.loc[mask_birth, "age_at_diagnosis_rev"] = "0"
        if "age_at_first_event_rev" in df.columns:
            mask_birth = df["age_at_first_event_rev"].astype(str).str.lower().isin({"birth", "at birth"})
            df.loc[mask_birth, "age_at_first_event_rev"] = "0"
        return df

    def _valid_duration_mask(self, df: pd.DataFrame) -> pd.Series:
        if "duration_bblock_to_event" not in df.columns:
            return pd.Series(True, index=df.index)
        return df["duration_bblock_to_event"].isna() | (df["duration_bblock_to_event"] >= 0)

    def _rename_qt_columns(self, df: pd.DataFrame) -> pd.DataFrame:
        rename_map = {
            "placed": "ICDplaced",
            "min": "QTmin",
            "max": "QTmax",
            "baseline": "QTbaseline",
        }
        for old, new in rename_map.items():
            # Check for columns with _rev suffix first, then _orig, then without suffix
            rev_col = f"{old}_rev"
            orig_col = f"{old}_orig"
            if rev_col in df.columns:
                df.rename(columns={rev_col: new}, inplace=True)
            elif orig_col in df.columns:
                df.rename(columns={orig_col: new}, inplace=True)
            elif old in df.columns:
                df.rename(columns={old: new}, inplace=True)
        return df

    def _derive_qtc_legacy(self, df: pd.DataFrame) -> pd.DataFrame:
        """Derive QTc for legacy format.

        Priority: on-BB QTc ("QTc after médication") > baseline > max > min.

        NOTE: An earlier version of this function used baseline only, on the
        assumption that legacy French files had no QTc-on-BB measurement. In
        fact the legacy workbook does contain a "QTc after médication" column
        with 71/71 non-null values. Preferring that column aligns the legacy
        path with `_derive_qtc_new_format` (which uses `qtc_on_bb` first) and
        keeps the `qtc` field semantically consistent across all France rows.
        """
        # Resolve the on-BB column defensively: normalization of the accented
        # French column name varies by load path, so look for any column
        # whose name starts with a qtc_* prefix and contains "after".
        qtc_on_bb_col = None
        for c in df.columns:
            if not isinstance(c, str):
                continue
            lowered = c.lower()
            if lowered.startswith("qtc") and "after" in lowered:
                qtc_on_bb_col = c
                break

        if qtc_on_bb_col is not None:
            qtc_on_bb = pd.to_numeric(df[qtc_on_bb_col], errors="coerce")
        else:
            qtc_on_bb = pd.Series(np.nan, index=df.index, dtype="float")

        qtc_baseline = pd.to_numeric(df.get("QTbaseline"), errors="coerce")
        qtc_max = pd.to_numeric(df.get("QTmax"), errors="coerce")
        qtc_min = pd.to_numeric(df.get("QTmin"), errors="coerce")

        # Priority order: on-BB > baseline > max > min
        qtc = qtc_on_bb.copy()
        for fallback in (qtc_baseline, qtc_max, qtc_min):
            qtc = qtc.fillna(fallback)
        df["QTc"] = qtc

        # Store individual measurements and source flag (matches new-format
        # processor so harmonize_france sees a consistent schema).
        df["qtc_on_bb"] = qtc_on_bb
        df["qtc_baseline"] = qtc_baseline
        df["qtc_max"] = qtc_max
        df["qtc_min"] = qtc_min

        df["qtc_source"] = np.where(
            pd.notna(qtc_on_bb),
            "on_bb",
            np.where(
                pd.notna(qtc_baseline),
                "baseline",
                np.where(
                    pd.notna(qtc_max),
                    "max",
                    np.where(pd.notna(qtc_min), "min", "missing"),
                ),
            ),
        )
        return df

    def _preserve_bblocker_names(self, df: pd.DataFrame) -> pd.DataFrame:
        """Preserve beta blocker medication names and create a combined column."""
        # Beta blocker columns from original dataset (will have _orig suffix after merge)
        bb_name_cols = ["name_orig", "name_1_orig", "name_2_orig", "name_3_orig"]

        # Create a combined column with all beta blocker names (non-null values)
        bb_names = []
        for col in bb_name_cols:
            if col in df.columns:
                bb_names.append(df[col].fillna(""))

        if bb_names:
            df["bblocker_names"] = pd.concat(bb_names, axis=1).apply(
                lambda row: "; ".join([str(x).strip() for x in row if x and str(x).strip()]),
                axis=1
            )

        return df

    def save_processed(self, df: pd.DataFrame, *, timestamp: Optional[str] = None) -> Path:
        """Write the processed French table to the output folder."""
        return self.save(df, self.paths.output_dir, timestamp=timestamp)

    def _calculate_age_event_or_followup_bblockers(self, df: pd.DataFrame) -> pd.DataFrame:
        """Calculate age at event or followup for patients on beta blockers.

        Logic:
        - If had_event_on_bblockers = 1: use age at first event on bblockers
        - If had_event_on_bblockers = 0: use age at last followup on bblockers
        - Only fill if age_event_or_followup_bblockers is not already defined
        """
        # Initialize column if it doesn't exist
        if "age_event_or_followup_bblockers" not in df.columns:
            df["age_event_or_followup_bblockers"] = np.nan

        # Determine the had_event indicator column name (may have _rev suffix after merge)
        event_col = None
        for col_name in ["had_event_on_bblockers_rev", "had_event_on_bblockers", "events_on_b_blockers_rev", "events_on_b_blockers"]:
            if col_name in df.columns:
                event_col = col_name
                break

        if event_col is None:
            return df

        # Find the age_a_first_event_on_blockers column (may have _rev suffix after merge)
        age_event_bb_col = None
        for col_name in ["age_a_first_event_on_blockers_rev", "age_a_first_event_on_blockers"]:
            if col_name in df.columns:
                age_event_bb_col = col_name
                break

        # Find age at last follow-up on bblockers column (created by _fix_bblocker_column_split)
        age_last_fu_bb_col = None
        for col_name in ["age_at_last_fu_bblockers_rev", "age_at_last_fu_bblockers", "age_at_last_fu_rev", "age_at_last_fu"]:
            if col_name in df.columns:
                age_last_fu_bb_col = col_name
                break

        for idx in df.index:
            # Skip if already defined
            if pd.notna(df.loc[idx, "age_event_or_followup_bblockers"]):
                continue

            had_event = df.loc[idx, event_col]

            if pd.isna(had_event) or had_event == 0:
                # No event - use age at last followup on bblockers
                if age_last_fu_bb_col:
                    last_fu_age = data_utils.extract_age_years(df.loc[idx, age_last_fu_bb_col])
                    if pd.notna(last_fu_age):
                        df.loc[idx, "age_event_or_followup_bblockers"] = last_fu_age
            elif had_event == 1:
                # Had event - use age at first event on bblockers if available
                if age_event_bb_col:
                    # Convert string like '30y', '3 months', 'birth' to numeric
                    event_age = data_utils.extract_age_years(df.loc[idx, age_event_bb_col])
                    if pd.notna(event_age):
                        df.loc[idx, "age_event_or_followup_bblockers"] = event_age

        return df
