"""rules/exclusions.py and rules/clinvar_group.py."""
import numpy as np
import pytest

from kcnh2_breakthrough.rules.clinvar_group import analysis_group
from kcnh2_breakthrough.rules.exclusions import EXCLUSION_CODES, exclusion_code
from kcnh2_breakthrough.rules.index_event import START_YEAR_EXCLUSION


@pytest.mark.parametrize("reason,code", [
    ("never on a beta-blocker (regimens: INT)", "E1"), ("untreated", "E1"), ("beta-blocker start age unknown", "E2"),
    ("duplicate record", "E3"), ("pathogenic variant in another LQTS gene: x", "E4"), ("site cell note: x", "E5"),
    ("no follow-up after beta-blocker start", "E6"), ("end of follow-up missing", "E6"), (START_YEAR_EXCLUSION, "E7"),
    (None, None), ("", None)])
def test_exclusion_codes(reason, code):
    assert exclusion_code(reason) == code


def test_unknown_reason_stops():
    with pytest.raises(ValueError):
        exclusion_code("some new reason")
    assert list(EXCLUSION_CODES) == [f"E{i}" for i in range(1, 8)]


@pytest.mark.parametrize("description,group,code", [
    ("Pathogenic", "P/LP", 1.0), ("Likely pathogenic", "P/LP", 1.0), ("Pathogenic/Likely pathogenic", "P/LP", 1.0),
    ("Benign", "Reference (0)", 0.0), ("Uncertain significance", "Reference (0)", 0.0),
    ("Not found", "Reference (0)", 0.0), ("Conflicting classifications of pathogenicity", "Reference (0)", 0.0),
    ("not provided", "Reference (0)", 0.0)])
def test_clinvar_groups(description, group, code):
    assert analysis_group(description) == (group, code)


def test_unknown_classification_is_unresolved():
    group, code = analysis_group("drug response")
    assert group == "Unresolved/conflicting" and np.isnan(code)
