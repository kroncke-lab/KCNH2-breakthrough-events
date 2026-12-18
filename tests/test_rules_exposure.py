"""rules/exposure.py: peak tail current and trafficking loss scales."""
import pandas as pd
import pytest

from kcnh2_breakthrough.rules import exposure as X


@pytest.mark.parametrize("raw,per10,pct", [(0.0, 0.0, 0.0), (2.0, 5.0, 50.0), (4.0, 10.0, 100.0)])
def test_loss_scales(raw, per10, pct):
    assert X.current_loss_per_10pct(raw) == pytest.approx(per10)
    assert X.trafficking_loss_per_10pct(raw) == pytest.approx(per10)
    assert X.loss_percent(raw) == pct


def test_current_above_wild_type_has_no_loss():
    # The variant table stores current above wild type as a 0 score (ingest/variant_features.py clips at 100 %).
    assert X.current_loss_per_10pct(0.0) == 0.0


def test_per_model_unit():
    s = pd.Series([0.2, 1.0])
    assert X.per_model_unit("LQT2_penetrance_adj", s).tolist() == pytest.approx([2.0, 10.0])
    assert X.per_model_unit("peak_tail", s).tolist() == X.current_loss_per_10pct(s).tolist()
