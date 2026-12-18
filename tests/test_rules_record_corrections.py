"""rules/record_corrections.py: guards on registry corrections (invented values)."""
import numpy as np
import pandas as pd
import pytest

from kcnh2_breakthrough.rules.record_corrections import matches_source, workbook_date


def test_matches_source_whole_value_or_first_word():
    assert matches_source("470 on BB", "470 on BB") and matches_source("470 ms", "470 on BB")
    assert not matches_source("480", "470 on BB") and not matches_source(np.nan, "470")


def test_workbook_date_without_correction():
    row = pd.Series({"MAYOID": "SYN-NONE", "1st Event Date": "2040-01-02", "2nd Event Date": None})
    assert workbook_date(row, "1st Event Date", "SYN-NONE") == pd.Timestamp("2040-01-02")
    assert pd.isna(workbook_date(row, "2nd Event Date", "SYN-NONE"))
    with pytest.raises(ValueError, match="Unresolved date"):
        workbook_date(pd.Series({"1st Event Date": "unknown"}), "1st Event Date", "SYN-NONE")
