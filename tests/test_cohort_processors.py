"""Tests that the cohort processor templates load and save locally."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from kcnh2_breakthrough.harmonise import text as data_utils
from kcnh2_breakthrough.ingest.milan import MilanItalyCohortProcessor
from kcnh2_breakthrough.ingest.japan import JapanCohortProcessor
from kcnh2_breakthrough.ingest.mayo import USAMayoCohortProcessor


def _fake_load_excel_factory(revised_df: pd.DataFrame, original_df: pd.DataFrame):
    def _fake_load_excel(path: Path | original_df, sheet: original_df | original_df, *, skiprows: original_df = 0) -> pd.DataFrame:
        filename = Path(path).name.lower()
        if "revised" in filename:
            return revised_df.copy()
        return original_df.copy()

    return _fake_load_excel


def _assert_basic_merge(df: pd.DataFrame) -> None:
    assert "id" in df.columns

    if "value_rev" in df.columns:
        assert df.loc[df["id"] == "a", "value_rev"].item() == 1
    elif "value" in df.columns:
        assert df.loc[df["id"] == "a", "value"].item() == 1

    if "value_orig" in df.columns:
        assert df.loc[df["id"] == "a", "value_orig"].item() == "x"


def _italy_revised_df() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "id": ["A", "B"],
            "value": [1, 2],
            "kcnh2_aminoacid_change": ["Q59R", "R27W"],
            "sex": ["m", "f"],
            "age_at_diagnosis_yrs": ["0.5", "12"],
            "age_at_bb": ["0.5", "10"],
            "age_at_first_ce_on_bb": ["20", "13"],
            "ce_on_bb": [0, 1],
            "qtc_on_bb": [580, 546],
            "basal_qtc": [570, 540],
        }
    )


def _japan_revised_df() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "id": ["A", "B"],
            "value": [1, 2],
            "protein": ["D16G", "H70Y"],
            "sex_male_1": [1, 0],
            "age_at_diagnosis": ["13", "14"],
            "age_at_start_of_beta_blocker": ["13", "15"],
            "age_at_1st_event": ["15", "16"],
            "true_events_yes_1_lqt2_cohort_t_aizawa": [0, 1],
            "baseline_qtc": [480.0, 510.0],
        }
    )


def _japan_collaboration_df() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "study_id": ["JP001", "JP002"],
            "family_id": ["F1", "F2"],
            "center_study_name": ["SUMS", "SUMS"],
            "variant": ["c.1A>G", "c.2G>T"],
            "protein": ["D16G", "H70Y"],
            "clinical_lqts_diagnosis": [1, 1],
            "proband": [1, 0],
            "age_at_diagnosis": ["13", "14"],
            "sex_male_1": [1, 0],
            "icd_placed": [0, 0],
            "qtc_baseline_pre_bb": [480.0, 510.0],
            "qtc_on_beta_blocker": [455.0, None],
            "beta_blocker_name": ["nadolol", "bisoprolol"],
            "age_at_bb_start": ["13", "15"],
            "age_at_1st_event_post_bb": ["23", None],
            "age_at_last_follow_up": ["30", "35"],
            "age_at_appropriate_icd_shock": [None, None],
        }
    )


def _usa_revised_df() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "id": ["A", "B"],
            "value": [1, 2],
            "protein": ["R27W", "S71P"],
            "sex": ["F", "M"],
            "date_of_birth": ["2036-01-01", "2041-06-15"],
            "date_of_diagnosis": ["2048-01-01", "2052-06-15"],
            "first_treatment_start_date": ["2048-06-01", "2052-12-01"],
            "last_date_mayo_followup": ["2068-01-01", "2076-06-15"],
            "1st_event_date": ["2068-01-01", ""],  # First patient has event, second doesn't
            "age_at_diagnosis_rev": ["12", "11"],
            "age_a_first_event_on_b_blockers_rev": ["32", ""],
            "events_on_b_blockers_rev": [1, 0],
            "baseline": [546, 470],
            "name": ["Nadolol", ""],
        }
    )


def _france_revised_df() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "id": ["A", "B"],
            "value": [1, 2],
            "protein": ["Q725R", "T436M"],
            "sex": ["female", "male"],
            "age_at_diagnosis": ["11", "7"],
            "age_a_first_event_on_b_blockers": ["", "9"],
            "events_on_b_blockers": [1, 0],
            "baseline": [470, 480],
            "name": ["Metoprolol", ""],
        }
    )


def _run_processor(processor_cls, monkeypatch, tmp_path):
    revised_df = _france_revised_df()
    if processor_cls is MilanItalyCohortProcessor:
        revised_df = _italy_revised_df()
    elif processor_cls is JapanCohortProcessor:
        revised_df = _japan_revised_df()
    elif processor_cls is USAMayoCohortProcessor:
        revised_df = _usa_revised_df()

    original_df = pd.DataFrame({"id": ["a", "b"], "value": ["x", "y"]})
    fake_loader = _fake_load_excel_factory(revised_df, original_df)
    monkeypatch.setattr(data_utils, "load_excel", fake_loader)

    processor = processor_cls(
        tmp_path,
        revised_filename="Revised.xlsx",
        original_filename="originals/Original.xlsx",
    )
    df = processor.process()
    _assert_basic_merge(df)
    output_path = processor.save_processed(df, timestamp="20240101")
    assert output_path.exists()
    assert output_path.parent == (tmp_path / "processed")
    return output_path


def test_usa_mayo_processor(monkeypatch, tmp_path):
    output_path = _run_processor(USAMayoCohortProcessor, monkeypatch, tmp_path)
    assert output_path.name.startswith("usa_mayo_kcnh2_breakthrough_20240101")


def test_usa_mayo_variant_id_prefers_kcnh2_gene_slot(tmp_path):
    processor = USAMayoCohortProcessor(tmp_path, revised_filename="unused.xlsx")
    df = pd.DataFrame(
        {
            "1st_gene": ["KCNQ1", "GENEX", "KCNH2", "KCNH2", "KCNH2"],
            "1st_amino_acid": [                     # invented labels; the typos are in the synthetic registry
                "p.Val141Ile",
                "p.Pro74Ser",
                "p.Leu4012Pro",
                "p.Asn33ser",
                "p.Gly9255Ser",
            ],
            "2nd_gene": ["KCNH2", "KCNH2", None, None, None],
            "2nd_amino_acid": ["p.Tyr1009Cys", "p.Asn470Asp", None, None, None],
        }
    )

    result = processor._calculate_variant_id(df)

    assert result["variant_id"].tolist() == ["Y1009C", "N470D", "L401P", "N33S", "G925S"]


def test_milan_processor(monkeypatch, tmp_path):
    output_path = _run_processor(MilanItalyCohortProcessor, monkeypatch, tmp_path)
    assert output_path.name.startswith("italy_milan_kcnh2_breakthrough_20240101")


def test_japan_processor(monkeypatch, tmp_path):
    output_path = _run_processor(JapanCohortProcessor, monkeypatch, tmp_path)
    assert output_path.name.startswith("japan_kcnh2_breakthrough_20240101")


def test_japan_processor_collaboration_template(monkeypatch, tmp_path):
    fake_loader = _fake_load_excel_factory(
        _japan_collaboration_df(),
        pd.DataFrame({"id": ["a", "b"], "value": ["x", "y"]}),
    )
    monkeypatch.setattr(data_utils, "load_excel", fake_loader)

    processor = JapanCohortProcessor(
        tmp_path,
        revised_filename="Revised.xlsx",
        revised_sheet="KCNH2_Collaboration_Data",
    )
    df = processor.process()

    assert df.loc[0, "QTc"] == 455.0
    assert df.loc[1, "QTc"] == 510.0
    assert df.loc[0, "QTc_on_BB"] == 455.0
    assert df.loc[0, "events_on_b_blockers"] == 1
    assert df.loc[0, "duration_bblock_to_event"] == 10.0
    assert df.loc[1, "events_on_b_blockers"] == 0
    assert df.loc[1, "age_event_bblock_num"] == 35.0
    assert df.loc[0, "beta_blocker_name"] == "nadolol"
