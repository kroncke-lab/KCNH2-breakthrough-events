"""Tests for the cohort combination utilities."""

from __future__ import annotations

import pandas as pd

from kcnh2_breakthrough.harmonise.combine import CohortCombiner


def _make_france_df() -> pd.DataFrame:
    """Create test fixture for French cohort matching harmonize_france expectations."""
    return pd.DataFrame(
        {
            "id": ["FR001"],
            "protein_rev": ["Q725R"],
            "sex_rev": ["female"],
            "qtc_baseline": [470],
            "age_at_diagnosis_rev": [11],
            "age_event_or_followup_bblockers": [12],
            "had_event_on_bblockers": pd.Series([1], dtype="Int64"),
            "name": ["Metoprolol"],  # bblocker name
        }
    )


def _make_italy_df() -> pd.DataFrame:
    """Create test fixture for Italy cohort matching harmonize_italy expectations."""
    return pd.DataFrame(
        {
            "id": ["IT001"],
            "protein": ["Q59R"],
            "sex": ["m"],
            "QTc": [580],
            "age_at_diagnosis": [0.5],
            "age_at_bb": [10],
            "age_event_or_followup_bblockers": [20],
            "events_on_b_blockers": pd.Series([0], dtype="Int64"),
            "bblocker_type_at_event": ["Propranolol"],
        }
    )


def _make_japan_df() -> pd.DataFrame:
    """Create test fixture for Japan cohort matching harmonize_japan expectations."""
    return pd.DataFrame(
        {
            "id": ["JP001", "JP002", "JP003"],
            "protein": ["D16G", "D16N", "V24I"],
            "sex": [1.0, 0.0, 2.0],
            "QTc": [480.1, 470.0, 460.0],
            "age_bb_start_num": [13, 14, 15],
            "age_event_bblock_num": [15, 16, 17],
            "events_on_b_blockers": pd.Series([0, 1, 0], dtype="Int64"),
            "beta_blocker_name": ["Nadolol", "Propranolol", "Atenolol"],
        }
    )


def _make_usa_df() -> pd.DataFrame:
    """Create test fixture for USA cohort matching harmonize_usa expectations."""
    return pd.DataFrame(
        {
            "id": ["US001", "US002"],
            "mayoid": ["SYN-USA-01", "SYN-USA-02"],
            "variant_id": ["R27W", "L413F"],
            "protein": ["R27W", "L413F"],
            "sex": ["F", "M"],
            "date_of_birth": ["2036-01-01", "2026-01-01"],
            "date_of_diagnosis": ["2048-01-01", "2035-01-01"],
            "first_treatment_start_date": ["2048-06-01", "2066-01-01"],
            "age_event_or_followup_bblockers": [32, 45],
            "events_on_b_blockers": pd.Series([1, 0], dtype="Int64"),
            "had_event_on_bblockers": pd.Series([1, 0], dtype="Int64"),
            "1st_qtc": [546, 470],
            "1st_qtc_date": ["2049-01-01", "2035-06-01"],
            "first_treatment_name": ["Nadolol", "Propranolol"],
            # SYN-USA-01 — beta-blocker first started at Mayo (TBM=No) so the
            # first_treatment_start_date is the genuine BB initiation.
            # SYN-USA-02 — patient was already on a beta-blocker before the first
            # Mayo visit (TBM=Yes); the Mayo first_treatment_start_date is
            # only a documentation date and using it as time zero produces
            # implausibly short follow-up. The combiner should fall back to
            # diagnosis age for this row.
            "treatment_before_mayo_yes_no": ["No", "Yes"],
        }
    )


def test_cohort_combiner_standardises_columns():
    combiner = CohortCombiner()
    combined = combiner.combine_cohorts(
        france_df=_make_france_df(),
        italy_df=_make_italy_df(),
        japan_df=_make_japan_df(),
        usa_df=_make_usa_df(),
    )

    assert combined.columns.tolist() == CohortCombiner.STANDARD_COLUMNS
    assert combined["cohort"].tolist() == [
        "france",
        "italy",
        "japan",
        "japan",
        "japan",
        "usa",
        "usa",
    ]
    assert combined.loc[0, "variant_id"] == "Q725R"
    assert combined.loc[1, "sex"] == "M"
    assert combined.loc[2, "qtc"] == 480.1
    assert combined.loc[2, "sex"] == "M"
    assert combined.loc[3, "sex"] == "F"
    assert pd.isna(combined.loc[4, "sex"])
    assert combined.loc[2, "bblocker_name"] == "Nadolol"
    assert combined.loc[5, "bblocker_name"] == "Nadolol"
    # Italy: bblocker_age_started (10) >= age_at_diagnosis (0.5), so the
    # combiner picks bblocker_age_started as time zero; duration = 20 - 10.
    assert combined.loc[1, "age_diagnosis_bblock"] == 10
    assert combined.loc[1, "duration_bblock_to_event_censoring"] == 10
    assert combined.loc[1, "time_zero_source"] == "bblocker_age_started"
    # USA SYN-USA-01: TBM=No → use bblocker_age_started (12.4); duration = 32 - 12.4.
    assert combined.loc[5, "treatment_before_mayo"] == "No"
    assert combined.loc[5, "time_zero_source"] == "bblocker_age_started"
    assert combined.loc[5, "age_diagnosis_bblock"] == combined.loc[5, "bblocker_age_started"]
    assert combined.loc[5, "duration_bblock_to_event_censoring"] == round(32 - 12.4, 1)
    # USA SYN-USA-02: TBM=Yes → keep diagnosis age (9.0); duration = 45 - 9.
    # bblocker_age_started (40.0) is the Mayo documentation date, not a true
    # initiation, and using it would give an implausibly short follow-up.
    assert combined.loc[6, "treatment_before_mayo"] == "Yes"
    assert combined.loc[6, "time_zero_source"] == "age_diagnosis_bblock"
    assert combined.loc[6, "age_diagnosis_bblock"] == 9.0
    assert combined.loc[6, "bblocker_age_started"] == 40.0
    assert combined.loc[6, "duration_bblock_to_event_censoring"] == 45 - 9.0
    # Japan: bb_start == diagnosis age by construction; alignment is a no-op.
    assert combined.loc[2, "time_zero_source"] == "japan_construction"


def test_harmonize_usa_prefers_kcnh2_gene_slot_over_existing_variant_id():
    combiner = CohortCombiner()
    usa = _make_usa_df().iloc[[0]].copy()
    usa["variant_id"] = ["V141I"]
    usa["1st_gene"] = ["KCNQ1"]
    usa["1st_amino_acid"] = ["p.Val141Ile"]
    usa["2nd_gene"] = ["KCNH2"]
    usa["2nd_amino_acid"] = ["p.Tyr1009Cys"]

    harmonized = combiner.harmonize_usa(usa)

    assert harmonized.loc[harmonized.index[0], "variant_id"] == "Y1009C"
    assert harmonized.loc[harmonized.index[0], "protein_orig"] == "p.Tyr1009Cys"
    assert harmonized.loc[harmonized.index[0], "protein_rev"] == "Y1009C"


def test_harmonize_france_corrects_cdna_protein_position_discordance():
    combiner = CohortCombiner()
    france = pd.DataFrame(
        {
            "id": ["FR001", "FR002", "FR003"],
            "protein_rev": ["V481A", "L265P", "A561V"],          # invented typos (synthetic registry)
            "protein_orig": ["p.Val 481 Ala", "p.Leu 265 Pro", "p.Ala 561 Val"],
            "nucleotide_orig": ["c.1253 T>C", "c.767 T>C", pd.NA],
            "sex_rev": ["female", "male", "female"],
            "qtc_baseline": [470, 480, 490],
            "age_at_diagnosis_rev": [11, 12, 13],
            "age_event_or_followup_bblockers": [20, 21, 22],
            "had_event_on_bblockers": pd.Series([0, 0, 0], dtype="Int64"),
        }
    )

    harmonized = combiner.harmonize_france(france)

    assert harmonized["variant_id"].tolist() == ["V418A", "L256P", "A561V"]
    assert harmonized["protein_orig"].tolist() == ["p.Val 481 Ala", "p.Leu 265 Pro", "p.Ala 561 Val"]
    assert harmonized["protein_rev"].tolist() == ["V418A", "L256P", "A561V"]
