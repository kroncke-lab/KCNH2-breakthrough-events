"""rules/time_zero.py and rules/events.py."""
import pytest

from kcnh2_breakthrough.rules import events, time_zero
from rule_helpers import D


def test_years_and_usa_entry():
    assert time_zero.years(365.25) == 1.0
    assert time_zero.usa_entry(D("2040-01-01"), D("2041-01-01")) == D("2041-01-01")
    assert time_zero.usa_entry(D("2042-01-01"), D("2041-01-01")) == D("2042-01-01")
    assert time_zero.age_site_duration(12.0, 20.5) == 8.5


def test_eighteen_usa_event_entries():
    assert len(events.EVENT_SLOTS) == 18 and events.EVENT_SLOTS[0] == "1st" and events.EVENT_SLOTS[-1] == "18th"


@pytest.mark.parametrize("label,cls", [("SCA", "strict"), ("VF arrest", "strict"), ("ICD shock", "ambiguous_ventricular"),
                                       ("TdP", "ambiguous_ventricular"), ("Seizure", "nonsevere"),
                                       ("syncope", "nonsevere"), ("palpitations", "unknown")])
def test_event_classes(label, cls):
    assert events.event_class(label) == cls
