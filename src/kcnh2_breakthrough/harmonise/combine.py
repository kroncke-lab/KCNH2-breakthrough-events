"""Cohort combiner: the processed site tables in one schema, one row per carrier."""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

from . import text as data_utils
from kcnh2_breakthrough.config import DAYS_PER_YEAR
from kcnh2_breakthrough.rules.variant_labels import france_cdna_corrections


class CohortCombiner:
    """Combines multiple processed cohort datasets with standardized column names."""

    # Expanded standard columns to capture all relevant fields
    STANDARD_COLUMNS = [
        # Core identifiers
        "cohort",
        "variant_id",
        "patient_id",

        # Demographics
        "sex",
        "age_diagnosis_bblock",
        "qtc",
        
        # Beta blocker treatment
        "age_event_or_followup_bblockers",
        "had_event_on_bblockers",  # Binary indicator: 1=had event, 0=no event
        "duration_bblock_to_event_censoring",
        "bblocker_name",
        "bblocker_age_started",
        "bblocker_duration",
        
        # Additional medications
        "med_2_name",
        "med_2_age_started",
        "med_2_duration",
        "med_3_name",
        "med_3_age_started",
        "med_3_duration",
        "med_4_name",
        "med_4_age_started",
        "med_4_duration",
        
        # ICD information
        "icd_placed",
        "age_at_icd_placement",
        "appropriate_shocks",
        
        # Clinical details
        "proband",
        "asymptomatic_carrier",
        "ventricular_tachycardia",
        "syncopal_events",
        "scd",
        "total_events",
        "events_per_year",
        
        # QT measurements
        "qtc_min",
        "qtc_max",
        "qtc_baseline",
        
        # Study metadata
        "study_id",
        "center_study_name",
        
        # Variant details (original and revised)
        "nucleotide_orig",
        "protein_orig",
        "nucleotide_rev",
        "protein_rev",

        # Time-zero provenance
        # Yes/No flag (USA only) indicating whether beta-blocker therapy was
        # initiated before the patient was first seen at the recording site.
        # Used to choose between Mayo first_treatment_start_date and the
        # site-recorded diagnosis date as time zero for the survival models.
        "treatment_before_mayo",
        # Source label set during cohort combination indicating which field
        # was used as time zero for each row (one of: bblocker_age_started,
        # age_diagnosis_bblock, age_diagnosis_bblock_default,
        # japan_construction).
        "time_zero_source",
    ]

    USA_QTC_RULES = ("first_on_therapy", "on_therapy_before_event")

    def __init__(self, usa_qtc_rule: str = "first_on_therapy"):
        """Initialize the cohort combiner.

        Parameters
        ----------
        usa_qtc_rule:
            How the USA (Mayo) QTc covariate is chosen from the up-to-seven dated ECGs.

            * ``"first_on_therapy"`` (default; the rule behind the published results):
              the first ECG dated on or after the first β-blocker start date, whenever it
              was recorded -- including after the breakthrough event.
            * ``"on_therapy_before_event"`` (added in the v2 audit): the first ECG dated on or
              after β-blocker start AND before the end of follow-up -- strictly before the
              breakthrough event for carriers with an event, on or before the last Mayo
              follow-up otherwise. If no such ECG exists, the latest ECG before β-blocker
              start (pre-treatment) is used; failing that, QTc is missing. This removes QTc
              values recorded after the outcome they are meant to predict.
        """
        if usa_qtc_rule not in self.USA_QTC_RULES:
            raise ValueError(f"usa_qtc_rule must be one of {self.USA_QTC_RULES}, got {usa_qtc_rule!r}")
        self.usa_qtc_rule = usa_qtc_rule

    # Columns introduced after the original schema; older combined CSVs may
    # not contain them. Their absence should not force a re-harmonization
    # (which would fail because raw column names are gone). Missing columns
    # are filled with NA in `combine_cohorts` before alignment runs.
    _OPTIONAL_HARMONIZED_COLUMNS = {"treatment_before_mayo", "time_zero_source"}

    def _is_harmonized(self, df: pd.DataFrame, cohort: str) -> bool:
        """Return True when a file is already in STANDARD_COLUMNS format."""
        required = set(self.STANDARD_COLUMNS) - self._OPTIONAL_HARMONIZED_COLUMNS
        if not required.issubset(df.columns):
            return False
        if "cohort" not in df.columns:
            return False
        cohorts = set(df["cohort"].dropna().astype(str).str.lower())
        return cohorts == {cohort}

    @staticmethod
    def _align_time_origin_to_beta_blocker_start(df: pd.DataFrame) -> pd.DataFrame:
        """Set time zero per row using cohort-aware logic.

        The historical column name `age_diagnosis_bblock` is retained for
        compatibility with downstream scripts, but the manuscript endpoint uses
        beta-blocker initiation as time zero. Choose the most defensible
        landmark for each cohort and record the source in `time_zero_source`:

        USA — uses the `treatment_before_mayo` flag to pick the landmark:
            * TBM=No → use `bblocker_age_started`. This is the genuine Mayo-
              recorded beta-blocker initiation date.
            * TBM=Yes → use `age_diagnosis_bblock`. The Mayo
              `first_treatment_start_date` for these patients is a
              documentation date for a regimen that was already in place,
              not the true initiation. Diagnosis age is the more reliable
              proxy for time on stable beta-blocker therapy and avoids the
              negative / spuriously short follow-up durations the
              first-treatment field produces for this subset.
            * Missing TBM → fall back to `age_diagnosis_bblock` as the
              conservative default.

        Italy / France — no explicit pre-site treatment flag is recorded.
        Use `bblocker_age_started` whenever it is at or after the
        site-recorded diagnosis age (the normal flow of dx → BB start).
        Where `bblocker_age_started < age_diagnosis_bblock`, treatment was
        almost certainly started elsewhere before site documentation; in
        that case fall back to `age_diagnosis_bblock` so duration is not
        anchored to a pre-care landmark.

        Japan — `bblocker_age_started == age_diagnosis_bblock` by
        construction in `harmonize_japan`; this function is a no-op for
        Japan beyond labelling the source.
        """
        aligned = df.copy()
        start = pd.to_numeric(aligned["bblocker_age_started"], errors="coerce")
        end = pd.to_numeric(aligned["age_event_or_followup_bblockers"], errors="coerce")
        dx = pd.to_numeric(aligned["age_diagnosis_bblock"], errors="coerce")
        cohort = aligned["cohort"].astype("string").str.lower()

        if "treatment_before_mayo" in aligned.columns:
            tbm = aligned["treatment_before_mayo"].astype("string").str.strip().str.lower()
        else:
            tbm = pd.Series(pd.NA, index=aligned.index, dtype="string")

        if "time_zero_source" not in aligned.columns:
            aligned["time_zero_source"] = pd.Series(pd.NA, index=aligned.index, dtype="string")
        else:
            aligned["time_zero_source"] = aligned["time_zero_source"].astype("string")

        # USA — TBM=No: use bblocker_age_started.
        usa_no = (cohort == "usa") & (tbm == "no") & start.notna() & end.notna()
        aligned.loc[usa_no, "age_diagnosis_bblock"] = start.loc[usa_no]
        aligned.loc[usa_no, "duration_bblock_to_event_censoring"] = end.loc[usa_no] - start.loc[usa_no]
        aligned.loc[usa_no, "time_zero_source"] = "bblocker_age_started"

        # USA — TBM=Yes: keep diagnosis age, recompute duration against it.
        usa_yes = (cohort == "usa") & (tbm == "yes") & dx.notna() & end.notna()
        aligned.loc[usa_yes, "duration_bblock_to_event_censoring"] = end.loc[usa_yes] - dx.loc[usa_yes]
        aligned.loc[usa_yes, "time_zero_source"] = "age_diagnosis_bblock"

        # USA — TBM unknown: fall back to diagnosis age (conservative default).
        usa_unknown = (cohort == "usa") & ~tbm.isin(["yes", "no"]) & dx.notna() & end.notna()
        aligned.loc[usa_unknown, "duration_bblock_to_event_censoring"] = end.loc[usa_unknown] - dx.loc[usa_unknown]
        aligned.loc[usa_unknown, "time_zero_source"] = "age_diagnosis_bblock_default"

        # Italy / France — max-rule: prefer bblocker_age_started when it is at
        # or after the site-recorded diagnosis age; otherwise fall back to
        # diagnosis age (treatment likely started before site documentation).
        other = cohort.isin(["italy", "france"]) & start.notna() & dx.notna() & end.notna()
        other_use_bb = other & (start >= dx)
        other_use_dx = other & (start < dx)

        aligned.loc[other_use_bb, "age_diagnosis_bblock"] = start.loc[other_use_bb]
        aligned.loc[other_use_bb, "duration_bblock_to_event_censoring"] = (
            end.loc[other_use_bb] - start.loc[other_use_bb]
        )
        aligned.loc[other_use_bb, "time_zero_source"] = "bblocker_age_started"

        aligned.loc[other_use_dx, "duration_bblock_to_event_censoring"] = (
            end.loc[other_use_dx] - dx.loc[other_use_dx]
        )
        aligned.loc[other_use_dx, "time_zero_source"] = "age_diagnosis_bblock"

        # Japan: no realignment beyond labelling provenance.
        japan = cohort == "japan"
        aligned.loc[japan & aligned["time_zero_source"].isna(), "time_zero_source"] = "japan_construction"

        return aligned

    @staticmethod
    def _normalise_sex(series: pd.Series) -> pd.Series:
        """Normalize sex values to M/F/NA."""
        def _convert(value) -> str:
            if pd.isna(value):
                return pd.NA
            text = str(value).strip()
            if not text:
                return pd.NA
            lowered = text.lower()

            numeric = pd.to_numeric(pd.Series([text]), errors="coerce").iloc[0]
            if pd.notna(numeric):
                if numeric == 1:
                    return "M"
                if numeric == 0:
                    return "F"
                return pd.NA

            if lowered in {"male", "m", "man"}:
                return "M"
            if lowered in {"female", "f", "woman"}:
                return "F"
            if lowered in {"na", "n/a", "unknown", "u"}:
                return pd.NA
            return text[0].upper()

        return series.map(_convert, na_action="ignore").astype("string")

    @staticmethod
    def _coalesced_series(df: pd.DataFrame, columns: list[str]) -> pd.Series:
        """Return the first non-missing value across a set of columns."""
        result = pd.Series(pd.NA, index=df.index, dtype="object")
        for col in columns:
            if col in df.columns:
                values = df[col].astype("string").str.strip()
                values = values.mask(values.eq(""))
                result = result.fillna(values)
        return result

    @staticmethod
    def _standardize_variant_series(series: pd.Series) -> pd.Series:
        """Normalize variant IDs and apply known source annotation fixes."""
        standardized = series.apply(data_utils.convert_protein_format)
        return standardized.replace("", pd.NA)

    @staticmethod
    def _apply_france_variant_annotation_corrections(harmonized: pd.DataFrame) -> pd.DataFrame:
        """French protein typos settled by the reported cDNA (rules/variant_labels.py)."""
        return france_cdna_corrections(harmonized)

    @staticmethod
    def _apply_usa_variant_annotation_corrections(harmonized: pd.DataFrame) -> pd.DataFrame:
        """Apply known USA Mayo source corrections to cached variant IDs."""
        corrected = harmonized.copy()
        corrected["variant_id"] = CohortCombiner._standardize_variant_series(corrected["variant_id"])
        if "protein_rev" in corrected.columns:
            protein_rev = CohortCombiner._standardize_variant_series(corrected["protein_rev"])
            corrected["protein_rev"] = protein_rev.fillna(corrected["variant_id"])
        return corrected

    def harmonize_france(self, df: pd.DataFrame) -> pd.DataFrame:
        """Harmonize French cohort data to standard format.

        Handles both new format (2026) and legacy format (2025).
        New format has QTc on BB available; legacy format uses baseline.
        """
        harmonized = pd.DataFrame(index=df.index)

        harmonized["cohort"] = "france"

        # Handle both new and legacy column names for variant_id
        if "protein" in df.columns:
            harmonized["variant_id"] = df["protein"]
        else:
            harmonized["variant_id"] = df.get("protein_rev")

        # Patient ID
        harmonized["patient_id"] = df["id"]

        # Sex - handle both formats
        if "sex" in df.columns:
            harmonized["sex"] = self._normalise_sex(df["sex"])
        else:
            harmonized["sex"] = self._normalise_sex(df.get("sex_rev"))

        # Age at BB start - handle both formats
        if "age_bb_start_num" in df.columns:
            harmonized["age_diagnosis_bblock"] = pd.to_numeric(df["age_bb_start_num"], errors="coerce")
        else:
            harmonized["age_diagnosis_bblock"] = pd.to_numeric(df.get("age_at_diagnosis_rev"), errors="coerce")

        # QTc - use the processor's QTc column which has correct priority
        # New format: QTc on BB > baseline (set by _derive_qtc_new_format)
        # Legacy format: baseline > max > min (set by _derive_qtc_legacy)
        if "QTc" in df.columns:
            harmonized["qtc"] = pd.to_numeric(df["QTc"], errors="coerce")
        else:
            # Fallback to manual priority
            empty = pd.Series(pd.NA, index=df.index)
            qtc_on_bb = pd.to_numeric(df.get("qtc_on_bb", empty), errors="coerce")
            qtc_baseline = pd.to_numeric(df.get("qtc_baseline", empty), errors="coerce")
            qtc_max = pd.to_numeric(df.get("qtc_max", empty), errors="coerce")
            qtc_min = pd.to_numeric(df.get("qtc_min", empty), errors="coerce")
            harmonized["qtc"] = qtc_on_bb.fillna(qtc_baseline).fillna(qtc_max).fillna(qtc_min)

        # Beta blocker information
        harmonized["age_event_or_followup_bblockers"] = pd.to_numeric(
            df.get("age_event_or_followup_bblockers"), errors="coerce"
        )
        harmonized["had_event_on_bblockers"] = pd.to_numeric(
            df.get("had_event_on_bblockers"), errors="coerce"
        ).fillna(0).astype(int)

        # Duration - use pre-calculated if available, otherwise calculate
        if "duration_bblock_to_event" in df.columns:
            harmonized["duration_bblock_to_event_censoring"] = pd.to_numeric(
                df["duration_bblock_to_event"], errors="coerce"
            )
        else:
            harmonized["duration_bblock_to_event_censoring"] = (
                harmonized["age_event_or_followup_bblockers"] - harmonized["age_diagnosis_bblock"]
            )

        # Beta blocker name - handle both formats
        if "bblocker_name" in df.columns:
            harmonized["bblocker_name"] = df["bblocker_name"]
        else:
            bblocker_name = df.get("name")
            bblocker_id = df.get("bblocker_id")
            if bblocker_name is not None and bblocker_id is not None:
                harmonized["bblocker_name"] = bblocker_name.fillna(bblocker_id)
            elif bblocker_name is not None:
                harmonized["bblocker_name"] = bblocker_name
            elif bblocker_id is not None:
                harmonized["bblocker_name"] = bblocker_id
            else:
                harmonized["bblocker_name"] = None

        # Age at BB start
        if "age_bb_start_num" in df.columns:
            harmonized["bblocker_age_started"] = pd.to_numeric(df["age_bb_start_num"], errors="coerce")
        else:
            harmonized["bblocker_age_started"] = pd.to_numeric(df.get("age_started"), errors="coerce")

        harmonized["bblocker_duration"] = pd.to_numeric(
            df.get("duration_bb_years", df.get("duration")), errors="coerce"
        )

        # Additional medications (legacy format only)
        harmonized["med_2_name"] = df.get("name_1")
        harmonized["med_2_age_started"] = pd.to_numeric(df.get("age_started_1"), errors="coerce")
        harmonized["med_2_duration"] = pd.to_numeric(df.get("duration_1"), errors="coerce")
        harmonized["med_3_name"] = df.get("name_2")
        harmonized["med_3_age_started"] = pd.to_numeric(df.get("age_started_2"), errors="coerce")
        harmonized["med_3_duration"] = pd.to_numeric(df.get("duration_2"), errors="coerce")
        harmonized["med_4_name"] = df.get("name_3")
        harmonized["med_4_age_started"] = pd.to_numeric(df.get("age_started_3"), errors="coerce")
        harmonized["med_4_duration"] = pd.to_numeric(df.get("duration_3"), errors="coerce")

        # ICD information
        harmonized["icd_placed"] = df.get("placed", df.get("icd_placed"))
        harmonized["age_at_icd_placement"] = pd.to_numeric(df.get("age_at_placement"), errors="coerce")
        harmonized["appropriate_shocks"] = df.get("appropriate_shocks", df.get("icd_shocks"))

        # Clinical details
        harmonized["proband"] = df.get("proband", df.get("proband_rev"))
        harmonized["asymptomatic_carrier"] = df.get("asymtomatic_carrier")
        harmonized["ventricular_tachycardia"] = df.get("ventricular_tachycardia")
        harmonized["syncopal_events"] = df.get("syncopal_events")
        harmonized["scd"] = df.get("scd")
        harmonized["total_events"] = pd.to_numeric(df.get("total"), errors="coerce")
        harmonized["events_per_year"] = pd.to_numeric(df.get("events_per_year"), errors="coerce")

        # QT measurements
        harmonized["qtc_min"] = pd.to_numeric(df.get("qtc_min"), errors="coerce")
        harmonized["qtc_max"] = pd.to_numeric(df.get("qtc_max"), errors="coerce")
        harmonized["qtc_baseline"] = pd.to_numeric(df.get("qtc_baseline"), errors="coerce")

        # Study metadata
        harmonized["study_id"] = df.get("study_id")
        harmonized["center_study_name"] = df.get("center_study_name")

        # Variant details
        harmonized["nucleotide_orig"] = df.get("nucleotide_orig")
        harmonized["protein_orig"] = df.get("protein_orig")
        harmonized["nucleotide_rev"] = df.get("nucleotide_rev")
        harmonized["protein_rev"] = df.get("protein_rev")

        # France has no analogous pre-site treatment flag.
        harmonized["treatment_before_mayo"] = pd.NA
        harmonized["time_zero_source"] = pd.NA

        harmonized = self._apply_france_variant_annotation_corrections(harmonized)

        return harmonized[self.STANDARD_COLUMNS]

    def harmonize_italy(self, df: pd.DataFrame) -> pd.DataFrame:
        """Harmonize Italy Milan cohort data to standard format."""
        harmonized = pd.DataFrame(index=df.index)

        # Core identifiers
        harmonized["cohort"] = "italy"
        harmonized["variant_id"] = df["protein"]
        harmonized["patient_id"] = df["id"]

        # Demographics
        harmonized["sex"] = self._normalise_sex(df["sex"])
        harmonized["age_diagnosis_bblock"] = pd.to_numeric(df["age_at_diagnosis"], errors="coerce")
        harmonized["qtc"] = pd.to_numeric(df["QTc"], errors="coerce")

        # Beta blocker information
        # Use the calculated age_event_or_followup_bblockers from processor
        # This field correctly uses age_at_first_ce_on_bb for patients with events
        # and age_at_last_fu for patients without events
        harmonized["age_event_or_followup_bblockers"] = pd.to_numeric(
            df.get("age_event_or_followup_bblockers"), errors="coerce"
        )
        # Binary indicator: 1 if had event on beta blockers, 0 otherwise
        # Use the events_on_b_blockers field calculated by the processor
        harmonized["had_event_on_bblockers"] = pd.to_numeric(
            df.get("events_on_b_blockers"), errors="coerce"
        ).fillna(0).astype(int)
        # Calculate duration as age_event_or_followup_bblockers - age_diagnosis_bblock
        harmonized["duration_bblock_to_event_censoring"] = (
            harmonized["age_event_or_followup_bblockers"] - harmonized["age_diagnosis_bblock"]
        )
        harmonized["bblocker_name"] = df.get("bblocker_type_at_event")
        harmonized["bblocker_age_started"] = pd.to_numeric(df.get("age_at_bb"), errors="coerce")
        harmonized["bblocker_duration"] = None
        
        # Additional medications
        harmonized["med_2_name"] = None
        harmonized["med_2_age_started"] = None
        harmonized["med_2_duration"] = None
        harmonized["med_3_name"] = None
        harmonized["med_3_age_started"] = None
        harmonized["med_3_duration"] = None
        harmonized["med_4_name"] = None
        harmonized["med_4_age_started"] = None
        harmonized["med_4_duration"] = None
        
        # ICD information
        harmonized["icd_placed"] = df.get("icd_placed")
        harmonized["age_at_icd_placement"] = pd.to_numeric(df.get("age_at_icd"), errors="coerce")
        harmonized["appropriate_shocks"] = None
        
        # Clinical details
        harmonized["proband"] = df.get("proband_status")
        harmonized["asymptomatic_carrier"] = None
        harmonized["ventricular_tachycardia"] = None
        harmonized["syncopal_events"] = None
        harmonized["scd"] = None
        harmonized["total_events"] = None
        harmonized["events_per_year"] = None
        
        # QT measurements
        harmonized["qtc_min"] = None
        harmonized["qtc_max"] = None
        harmonized["qtc_baseline"] = pd.to_numeric(df.get("QTbaseline"), errors="coerce")
        
        # Study metadata
        harmonized["study_id"] = None
        harmonized["center_study_name"] = None
        
        # Variant details
        harmonized["nucleotide_orig"] = df.get("nucleotide")
        harmonized["protein_orig"] = df.get("protein")
        harmonized["nucleotide_rev"] = None
        harmonized["protein_rev"] = None

        # Italy has no analogous pre-site treatment flag.
        harmonized["treatment_before_mayo"] = pd.NA
        harmonized["time_zero_source"] = pd.NA

        return harmonized[self.STANDARD_COLUMNS]

    def harmonize_japan(self, df: pd.DataFrame) -> pd.DataFrame:
        """Harmonize Japanese cohort data to standard format."""
        harmonized = pd.DataFrame(index=df.index)

        # Core identifiers
        harmonized["cohort"] = "japan"
        harmonized["variant_id"] = df["protein"]

        # Create patient_id: use id (Study_ID) if not blank, otherwise DNA_ID_Family_ID
        harmonized["patient_id"] = df.apply(
            lambda row: str(row.get("id", "")).strip() if pd.notna(row.get("id")) and str(row.get("id", "")).strip()
            else f"{row.get('dna_id', '')}_{row.get('family_id', '')}",
            axis=1
        )

        # Demographics
        harmonized["sex"] = self._normalise_sex(df["sex"])

        # Use age_bb_start_num as diagnosis age (beta-blocker start age)
        # This is now the first numeric value extracted from 'Age at start of beta-blocker'
        harmonized["age_diagnosis_bblock"] = pd.to_numeric(df.get("age_bb_start_num"), errors="coerce")

        harmonized["qtc"] = pd.to_numeric(df.get("QTc"), errors="coerce")

        # Beta blocker information
        # age_event_bblock_num is either:
        # - age at first event that occurred AFTER beta-blocker start (if events_on_b_blockers=1)
        # - age at last follow-up (if events_on_b_blockers=0)
        harmonized["age_event_or_followup_bblockers"] = pd.to_numeric(
            df.get("age_event_bblock_num"), errors="coerce"
        )

        # Binary indicator: 1 if had event on beta blockers, 0 otherwise
        # This was calculated in _calculate_events_on_bblockers
        harmonized["had_event_on_bblockers"] = pd.to_numeric(
            df.get("events_on_b_blockers"), errors="coerce"
        ).fillna(0).astype(int)

        # Calculate duration as age_event_or_followup_bblockers - age_diagnosis_bblock
        harmonized["duration_bblock_to_event_censoring"] = (
            harmonized["age_event_or_followup_bblockers"] - harmonized["age_diagnosis_bblock"]
        )
        harmonized["bblocker_name"] = df.get("beta_blocker_name")
        harmonized["bblocker_age_started"] = pd.to_numeric(
            df.get("age_bb_start_num"), errors="coerce"
        )
        harmonized["bblocker_duration"] = pd.to_numeric(
            df.get("duration_beta_blocker"), errors="coerce"
        )
        
        # Additional medications
        harmonized["med_2_name"] = None
        harmonized["med_2_age_started"] = None
        harmonized["med_2_duration"] = None
        harmonized["med_3_name"] = None
        harmonized["med_3_age_started"] = None
        harmonized["med_3_duration"] = None
        harmonized["med_4_name"] = None
        harmonized["med_4_age_started"] = None
        harmonized["med_4_duration"] = None
        
        # ICD information
        harmonized["icd_placed"] = df.get("icd_placed")
        harmonized["age_at_icd_placement"] = None
        harmonized["appropriate_shocks"] = None
        
        # Clinical details
        harmonized["proband"] = df.get("proband")
        harmonized["asymptomatic_carrier"] = None
        harmonized["ventricular_tachycardia"] = None
        harmonized["syncopal_events"] = None
        harmonized["scd"] = None
        harmonized["total_events"] = None
        harmonized["events_per_year"] = None
        
        # QT measurements
        harmonized["qtc_min"] = None
        harmonized["qtc_max"] = None
        harmonized["qtc_baseline"] = pd.to_numeric(df.get("QTbaseline"), errors="coerce")
        
        # Study metadata
        harmonized["study_id"] = df.get("dna_id")
        harmonized["center_study_name"] = df.get("center_study")
        
        # Variant details
        harmonized["nucleotide_orig"] = df.get("nucleotide")
        harmonized["protein_orig"] = df.get("protein")
        harmonized["nucleotide_rev"] = None
        harmonized["protein_rev"] = None

        # Japan has no analogous pre-site treatment flag; bb_start equals
        # diagnosis age by construction so the alignment step is a no-op.
        harmonized["treatment_before_mayo"] = pd.NA
        harmonized["time_zero_source"] = pd.NA

        return harmonized[self.STANDARD_COLUMNS]

    # ------------------------------------------------------------------ USA QTc
    _USA_ECG_SLOTS = ("1st", "2nd", "3rd", "4th", "5th", "6th", "7th")
    _USA_EVENT_DATE_COLS = (
        "1st_event_date", "2nd_event_date", "3rd_event_date",
        "4th_event_date", "5th_event_date", "6th_event_date",
    )

    @classmethod
    def usa_end_of_followup(cls, df: pd.DataFrame) -> pd.DataFrame:
        """Exact end-of-follow-up date per USA carrier, mirroring USAMayoCohortProcessor.

        The breakthrough event is the first event dated STRICTLY after the first β-blocker
        start date; without one, follow-up ends at ``last_date_mayo_followup``. Returns
        columns ``end_date`` and ``event`` (1 if the end date is a breakthrough event).
        """
        start = pd.to_datetime(df.get("first_treatment_start_date"), errors="coerce")
        last_fu = pd.to_datetime(df.get("last_date_mayo_followup"), errors="coerce")
        first_event = pd.Series(pd.NaT, index=df.index)
        for col in cls._USA_EVENT_DATE_COLS:
            if col not in df.columns:
                continue
            d = pd.to_datetime(df[col], errors="coerce")
            after = d.notna() & start.notna() & (d > start)
            better = after & (first_event.isna() | (d < first_event))
            first_event = first_event.where(~better, d)
        event = first_event.notna().astype(int)
        end_date = first_event.where(event == 1, last_fu)
        return pd.DataFrame({"end_date": end_date, "event": event}, index=df.index)

    @classmethod
    def select_usa_qtc(cls, df: pd.DataFrame, rule: str = "first_on_therapy") -> pd.DataFrame:
        """Choose the QTc value for each USA carrier.

        Returns a frame with ``qtc`` (ms), ``qtc_date`` and ``qtc_timing``, one of
        ``on_therapy`` / ``on_therapy_after_end`` (legacy rule only: the chosen ECG
        postdates the event or last follow-up) / ``pre_treatment`` / ``none``.
        """
        if rule not in cls.USA_QTC_RULES:
            raise ValueError(f"unknown usa_qtc_rule {rule!r}")
        start = pd.to_datetime(df.get("first_treatment_start_date"), errors="coerce")
        end = cls.usa_end_of_followup(df)
        out = pd.DataFrame({"qtc": np.nan, "qtc_date": pd.NaT, "qtc_timing": "none"}, index=df.index)
        for i in df.index:
            ecgs = []
            for k in cls._USA_ECG_SLOTS:
                d = pd.to_datetime(df.at[i, f"{k}_qtc_date"], errors="coerce") if f"{k}_qtc_date" in df.columns else pd.NaT
                v = pd.to_numeric(df.at[i, f"{k}_qtc"], errors="coerce") if f"{k}_qtc" in df.columns else np.nan
                if pd.notna(d) and pd.notna(v):
                    ecgs.append((d, float(v)))
            if pd.isna(start.at[i]) or not ecgs:
                continue
            end_date, had_event = end.at[i, "end_date"], end.at[i, "event"]
            if rule == "first_on_therapy":
                # Published rule, reproduced exactly: the LOWEST-NUMBERED slot dated on or
                # after β-blocker start. Slots are not always in date order,
                # so this is not always the earliest on-therapy ECG.
                slot_order = [e for e in ecgs if e[0] >= start.at[i]]
                if slot_order:
                    d, v = slot_order[0]
                    late = pd.notna(end_date) and (d >= end_date if had_event else d > end_date)
                    out.loc[i, ["qtc", "qtc_date", "qtc_timing"]] = [v, d, "on_therapy_after_end" if late else "on_therapy"]
                continue
            # rule == "on_therapy_before_event": true date order
            ecgs.sort(key=lambda x: x[0])
            on_therapy = [e for e in ecgs if e[0] >= start.at[i]]
            if pd.notna(end_date):
                in_window = [e for e in on_therapy if (e[0] < end_date if had_event else e[0] <= end_date)]
            else:
                in_window = on_therapy
            if in_window:
                d, v = in_window[0]
                out.loc[i, ["qtc", "qtc_date", "qtc_timing"]] = [v, d, "on_therapy"]
                continue
            pre = [e for e in ecgs if e[0] < start.at[i]]
            if pre:
                d, v = pre[-1]
                out.loc[i, ["qtc", "qtc_date", "qtc_timing"]] = [v, d, "pre_treatment"]
        return out

    def harmonize_usa(self, df: pd.DataFrame) -> pd.DataFrame:
        """Harmonize USA Mayo cohort data to standard format."""
        harmonized = pd.DataFrame(index=df.index)
        
        # Core identifiers
        harmonized["cohort"] = "usa"
        
        raw_protein = data_utils.select_amino_acid_for_gene(df, "KCNH2")
        fallback_variant = self._coalesced_series(df, ["variant_id", "protein", "protein_rev"])
        converted_variant = self._standardize_variant_series(raw_protein)

        # Variant ID - prefer the KCNH2 gene/amino-acid pair when present.
        harmonized["variant_id"] = converted_variant.fillna(
            self._standardize_variant_series(fallback_variant)
        )
        
        # Patient ID - Mayo uses 'mayoid' as the patient identifier
        harmonized["patient_id"] = df.get("mayoid", df.get("id", pd.Series(dtype=object)))

        # Demographics
        harmonized["sex"] = self._normalise_sex(df["sex"])

        # Calculate age at diagnosis from dates
        dob = pd.to_datetime(df["date_of_birth"], errors="coerce")
        diagnosis_date = pd.to_datetime(df["date_of_diagnosis"], errors="coerce")
        harmonized["age_diagnosis_bblock"] = ((diagnosis_date - dob).dt.days / DAYS_PER_YEAR).round(1)
        
        # QTc covariate: chosen from the dated ECG slots according to self.usa_qtc_rule
        # (see __init__). The selection lives in select_usa_qtc() so it can be tested
        # and audited on its own.
        treatment_start = pd.to_datetime(df["first_treatment_start_date"], errors="coerce")
        selection = self.select_usa_qtc(df, getattr(self, "usa_qtc_rule", "first_on_therapy"))
        harmonized["qtc"] = selection["qtc"]
        
        # Beta blocker information
        harmonized["age_event_or_followup_bblockers"] = pd.to_numeric(
            df.get("age_event_or_followup_bblockers", df.get("age_event_bblock_num", pd.Series(dtype="float"))),
            errors="coerce"
        )
        # Binary indicator: use events_on_b_blockers from source data
        # This field is correctly calculated in the processor to be 1 only if there was an event
        harmonized["had_event_on_bblockers"] = pd.to_numeric(
            df.get("events_on_b_blockers"), errors="coerce"
        ).fillna(0).astype(int)
        # Calculate duration as age_event_or_followup_bblockers - age_diagnosis_bblock
        harmonized["duration_bblock_to_event_censoring"] = (
            harmonized["age_event_or_followup_bblockers"] - harmonized["age_diagnosis_bblock"]
        )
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

        # USA — propagate the Treatment-Before-Mayo flag verbatim. This is the
        # critical input that makes the time-zero realignment defensible for
        # patients whose beta-blocker therapy was initiated before the first
        # Mayo visit, i.e. patients for whom `first_treatment_start_date` is a
        # documentation date rather than the true initiation date.
        tbm_raw = df.get("treatment_before_mayo_yes_no")
        if tbm_raw is not None:
            harmonized["treatment_before_mayo"] = tbm_raw.astype("string").str.strip()
        else:
            harmonized["treatment_before_mayo"] = pd.NA
        harmonized["time_zero_source"] = pd.NA

        harmonized = self._apply_usa_variant_annotation_corrections(harmonized)

        return harmonized[self.STANDARD_COLUMNS]

    def combine_cohorts(
        self,
        france_df: Optional[pd.DataFrame] = None,
        italy_df: Optional[pd.DataFrame] = None,
        japan_df: Optional[pd.DataFrame] = None,
        usa_df: Optional[pd.DataFrame] = None,
    ) -> pd.DataFrame:
        """
        Combine multiple cohort datasets into a single standardized dataset.
        
        Args:
            france_df: Processed French cohort dataframe
            italy_df: Processed Italy Milan cohort dataframe
            japan_df: Processed Japanese cohort dataframe
            usa_df: Processed USA Mayo cohort dataframe
            
        Returns:
            Combined dataframe with standardized columns
        """
        def _select_or_harmonize(df, cohort_label, harmonizer):
            if self._is_harmonized(df, cohort_label):
                # Pre-harmonized rows (older saved CSVs) may not include the
                # optional provenance columns; fill them with NA so the slice
                # below succeeds.
                pre = df.copy()
                for optional in self._OPTIONAL_HARMONIZED_COLUMNS:
                    if optional not in pre.columns:
                        pre[optional] = pd.NA
                return pre[self.STANDARD_COLUMNS].copy()
            return harmonizer(df)

        dfs_to_combine = []

        if france_df is not None and not france_df.empty:
            harmonized = _select_or_harmonize(france_df, "france", self.harmonize_france)
            harmonized = self._apply_france_variant_annotation_corrections(harmonized)
            dfs_to_combine.append(harmonized)
            print(f"Added France cohort: {len(harmonized)} rows")

        if italy_df is not None and not italy_df.empty:
            harmonized = _select_or_harmonize(italy_df, "italy", self.harmonize_italy)
            dfs_to_combine.append(harmonized)
            print(f"Added Italy cohort: {len(harmonized)} rows")

        if japan_df is not None and not japan_df.empty:
            harmonized = _select_or_harmonize(japan_df, "japan", self.harmonize_japan)
            dfs_to_combine.append(harmonized)
            print(f"Added Japan cohort: {len(harmonized)} rows")

        if usa_df is not None and not usa_df.empty:
            harmonized = _select_or_harmonize(usa_df, "usa", self.harmonize_usa)
            harmonized = self._apply_usa_variant_annotation_corrections(harmonized)
            dfs_to_combine.append(harmonized)
            print(f"Added USA cohort: {len(harmonized)} rows")
        
        if not dfs_to_combine:
            raise ValueError("No cohort datasets provided for combination")
        
        # Combine all datasets
        combined = pd.concat(dfs_to_combine, axis=0, ignore_index=True)

        # Backfill optional columns that may be absent on rows copied from
        # older harmonized CSVs (pre-2026-05 schema).
        for optional in self._OPTIONAL_HARMONIZED_COLUMNS:
            if optional not in combined.columns:
                combined[optional] = pd.NA

        # Ensure column order matches STANDARD_COLUMNS
        combined = combined[self.STANDARD_COLUMNS]
        combined = self._align_time_origin_to_beta_blocker_start(combined)

        print(f"\nTotal combined dataset: {len(combined)} rows from {len(dfs_to_combine)} cohorts")

        # Remove rows with missing values in key columns
        required_columns = [
            "variant_id",
            "patient_id",
            "sex",
            "age_diagnosis_bblock",
            "qtc",
            "age_event_or_followup_bblockers",
            "had_event_on_bblockers",
            "duration_bblock_to_event_censoring",
        ]

        print(f"\nTotal combined dataset (before any filtering):")
        print(f"Total rows: {len(combined)}")
        for cohort in combined["cohort"].unique():
            cohort_count = len(combined[combined["cohort"] == cohort])
            print(f"  {cohort}: {cohort_count} patients")

        # Print missing value counts for all columns
        print(f"\nMissing values in all columns:")
        missing_summary = combined.isna().sum()
        print(missing_summary)

        return combined

    @staticmethod
    def _load_csv(path: Optional[Path]) -> Optional[pd.DataFrame]:
        """Load a CSV file if path is provided and exists."""
        if path is None:
            return None
        if not path.exists():
            raise FileNotFoundError("Processed CSV not found: {path}")
        return pd.read_csv(path)

    def combine_from_files(
        self,
        france_csv: Optional[Path] = None,
        italy_csv: Optional[Path] = None,
        japan_csv: Optional[Path] = None,
        usa_csv: Optional[Path] = None,
    ) -> pd.DataFrame:
        """
        Combine cohort datasets from CSV files.
        
        Args:
            france_csv: Path to processed French cohort CSV
            italy_csv: Path to processed Italy Milan cohort CSV
            japan_csv: Path to processed Japanese cohort CSV
            usa_csv: Path to processed USA Mayo cohort CSV
            
        Returns:
            Combined dataframe with standardized columns
        """
        france_df = self._load_csv(france_csv)
        italy_df = self._load_csv(italy_csv)
        japan_df = self._load_csv(japan_csv)
        usa_df = self._load_csv(usa_csv)
        
        return self.combine_cohorts(
            france_df=france_df,
            italy_df=italy_df,
            japan_df=japan_df,
            usa_df=usa_df,
        )
