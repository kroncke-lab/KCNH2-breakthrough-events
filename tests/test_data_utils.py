"""Tests of the text parsing helpers (ages, numbers, protein labels)."""
import math

import pytest

pandas = pytest.importorskip("pandas")

data_utils = pytest.importorskip("kcnh2_breakthrough.harmonise.text")


def test_extract_age_years_handles_mixed_formats():
    values = ["25 years", "4,5", "At birth", None, " "]
    # "At birth" correctly returns 0.0 (age at birth = 0 years)
    expected = [25.0, 4.5, 0.0, math.nan, math.nan]
    result = [data_utils.extract_age_years(v) for v in values]
    for res, exp in zip(result, expected):
        if math.isnan(exp):
            assert math.isnan(res)
        else:
            assert res == exp


def test_convert_protein_format_triplet_conversion():
    assert data_utils.convert_protein_format("p. Ala 123 Gly") == "A123G"
    assert data_utils.convert_protein_format("p. Ala 123 dup") == "A123Ins"
    assert data_utils.convert_protein_format("p. Ala 123 del") == "A123Del"
    assert data_utils.convert_protein_format("p.Asn33ser") == "N33S"
    assert data_utils.convert_protein_format("p.Leu212Met") == "L212M"
    # invented impossible positions listed in the synthetic registry (table USA_POSITION_TYPO)
    assert data_utils.convert_protein_format("p.Leu4012Pro") == "L401P"
    assert data_utils.convert_protein_format("G9255S") == "G925S"


def test_convert_to_binary_events_coerces_numeric_and_text():
    series = data_utils.convert_to_binary_events(["0", "2", "repetition", "", None])
    assert series.tolist() == [0, 1, 1, 0, 0]
    assert str(series.dtype) == "Int64"


def test_ensure_non_negative_masks_negatives():
    series = pandas.Series([1.0, -0.1, 2.0])
    cleaned = data_utils.ensure_non_negative(series)
    assert math.isnan(cleaned.iloc[1])
    assert cleaned.iloc[0] == 1.0
    assert cleaned.iloc[2] == 2.0
