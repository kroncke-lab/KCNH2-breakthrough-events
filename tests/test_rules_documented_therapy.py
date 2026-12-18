"""rules/documented_therapy.py: beta-blocker names, treatment courses (invented regimens)."""
import numpy as np
import pytest

from kcnh2_breakthrough.rules import documented_therapy as T
from rule_helpers import D


@pytest.mark.parametrize("name,is_bb", [
    ("Nadolol", True), ("Propanolol", True), ("Naolol", True), ("Labetalol", True), ("Metorpolol", True),
    ("Pacemaker + propranolol", True), ("BB", True), ("INT", False), ("Atrial pacing ", False),
    ("LCSD monotherapy", False), ("Mexiletine", False), ("ICD", False), ("Untreated", False),
])
def test_beta_blocker_names(name, is_bb):
    assert bool(T.BETA_BLOCKER.search(name)) is is_bb


@pytest.mark.parametrize("name,is_stop", [("INT", True), ("Untreated", True), ("No treatment", True),
                                          ("LCSD monotherapy", True), ("Mexiletine + ranolazine", True),
                                          ("Mexiletine + nadolol", False), ("ICD", False), ("Pacing", False), ("LCSD", False), ("Nadolol", False)])
def test_explicit_stop_entries(name, is_stop):
    assert bool(T.NO_BETA_BLOCKER.search(name)) is is_stop


def test_courses_sort_entries_and_device_additions_do_not_stop():
    courses = T.treatment_courses([(D("2048-03-01"), "Untreated"), (D("2048-01-01"), "Nadolol"),
                                   (D("2048-02-01"), "ICD"), (D("2048-04-01"), "Propranolol")])
    assert courses[0] == (D("2048-01-01"), D("2048-03-01"))
    assert courses[1][0] == D("2048-04-01") and courses[1][1] == D.max.normalize()


def test_undated_entries_are_ignored_and_conflicts_fail():
    assert T.treatment_courses([(D("NaT"), "Nadolol")]) == []
    with pytest.raises(ValueError, match="Conflicting"):
        T.treatment_courses([(D("2048-01-01"), "Nadolol"), (D("2048-01-01"), "Untreated")])


def test_first_beta_blocker_and_first_stop():
    regimens = [(D("2040-01-01"), "INT"), (D("2041-01-01"), "Nadolol"), (D("2041-06-01"), "ICD"),
                (D("2042-01-01"), "Untreated")]
    i = T.first_beta_blocker(regimens)
    assert i == 1
    assert T.first_stop_after(regimens, i, D("2041-01-01")) == D("2042-01-01")
    assert T.first_beta_blocker([(D("2040-01-01"), "INT")]) is None


def test_france_other_beta_blocker_start():
    assert T.france_other_beta_blocker_start([("nadolol", "12"), ("Betablockers", 9), ("aspirin", 3)]) == 9
    assert np.isnan(T.france_other_beta_blocker_start([("none", 4), (np.nan, np.nan)]))
    assert T.france_names_beta_blocker(["none", "bisoprolol"]) and not T.france_names_beta_blocker(["none", None])
