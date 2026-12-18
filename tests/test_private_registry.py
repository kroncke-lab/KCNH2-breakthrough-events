"""Loader tests for the private record-level registry (invented records only)."""
from pathlib import Path

import pytest

from kcnh2_breakthrough import private_registry as PR

UNIT = Path(__file__).resolve().parent / "fixtures/registry.unit.yaml"


@pytest.fixture
def unit_registry(monkeypatch):
    monkeypatch.setenv(PR.SYNTHETIC_ENV, "1")
    monkeypatch.setenv(PR.REGISTRY_ENV, str(UNIT))
    PR.clear_cache()
    yield PR.load_registry()
    PR.clear_cache()


def test_every_table_round_trips(unit_registry):
    t = PR.legacy_tables(unit_registry)
    assert set(PR.TABLES) <= set(vars(t))
    assert t.USA_DATE_CORRECTIONS[("SYN-USA-01", "2nd_event_date")] == ("1/1/20100", "2010-01-01", "invented: year typo")
    assert t.JAPAN_QTC_TEXT[("SYN-CENTRE", "SYN-JPN-03")] == ("qtc_baseline", "470 on BB", 470.0, "invented")
    assert t.FRANCE_BB_START_AGE["SYN-FRA-01"][0] == 5 / 12
    assert t.FRANCE_BB_START_AGE["SYN-FRA-02"][0] == 10 / 365.25
    assert t.FRANCE_BB_START_AGE["SYN-FRA-03"][0] == 0.0
    assert t.SECOND_GENE_PATHOGENIC[("usa", "SYN-USA-02")] == "invented truncating variant"
    assert t.MAYO_KCNQ1_VUS_RELATIVES == ("SYN-USA-04",)
    assert t.FRANCE_NOT_CARRIED["SYN-FRA-06"] == ("E2", "invented")
    assert t.JAPAN_BB_STOP_AGE[("SYN-CENTRE", "SYN-JPN-04")] == (20.0, "invented")
    assert t.FRANCE_SOURCE_VALUE_FIX[("SYN-FRA-11", "age_at_diagnosis_rev")] == "30"
    assert t.JAPAN_VARIANT_NOTES == {"SYN-JPN-05": "invented note"}
    assert t.JAPAN_DUPLICATE_SENSITIVITY == {"drop_one": ["japan:SYN-JPN-06"], "drop_both": ["japan:SYN-JPN-06", "japan:SYN-JPN-07"]}
    assert t.FRANCE_IDENTITY_ANSWER == {"SYN-FRA-12": ("A10B", "c.28A>G", "A10B", "c.400C>T", False, True),
                                        "SYN-FRA-13": ("C20D", "c.58G>A", "C20E", "", True, False)}
    assert t.FRANCE_IDENTITY_UNRESOLVED == {"SYN-FRA-12": ("A10B", "invented")}
    assert t.FRANCE_CDNA_TYPO == {("A01B", "C.31A>G"): "A10B"} and t.USA_POSITION_TYPO == {"a99991b": "A9999B"}
    assert t.USA_FEATURE_KEY == {"Xaa5del": ("X5Del", "invented")} and t.ITALY_FEATURE_KEY == {"X6dup": ("p.Xaa6dup", "invented")}
    assert list(PR.summary_by_category(unit_registry).columns) == ["category", "site", "count"]


def _doc(entries, synthetic=True):
    return "schema: kcnh2-registry/1\nsynthetic: %s\nentries:\n%s" % ("true" if synthetic else "false", entries)


def test_unquoted_number_is_rejected_without_echo():
    text = _doc("  - {row: X1, table: FRANCE_EXCLUDE, category: exclusion_untreated, site: japan, record: 91234}\n")
    with pytest.raises(PR.RegistryError) as e:
        PR.parse_registry(text)
    assert "X1" in str(e.value) and "91234" not in str(e.value)


def test_duplicate_and_bad_format_are_rejected():
    row = "  - {row: %s, table: FRANCE_EXCLUDE, category: exclusion_untreated, site: france, record: \"SYN-FRA-01\"}\n"
    with pytest.raises(PR.RegistryError, match="duplicate key"):
        PR.parse_registry(_doc(row % "A" + row % "B"))
    with pytest.raises(PR.RegistryError, match="record format"):
        PR.parse_registry(_doc(row % "A", synthetic=False))
    with pytest.raises(PR.RegistryError, match="category"):
        PR.parse_registry(_doc("  - {row: A, table: FRANCE_EXCLUDE, category: date_fix, site: france, record: \"SYN-FRA-01\"}\n"))


def test_identity_entries_are_checked():
    answer = ("  - {row: A, table: FRANCE_IDENTITY_ANSWER, category: identity_answer, site: france, record: \"SYN-FRA-01\", "
              "field: %s, source_value: \"%s\", used_value: \"A1C|\", code: %s}\n")
    assert PR.parse_registry(_doc(answer % ("registry", "A1B|c.1A>G", "resolved"))).entries[0].code == "resolved"
    for bad in [("registry", "A1B", "resolved"), ("registry", "A1B|", "resolved"), ("both", "A1B|c.1A>G", "resolved"),
                ("registry", "A1B|c.1A>G", "maybe")]:
        with pytest.raises(PR.RegistryError):
            PR.parse_registry(_doc(answer % bad))
    with pytest.raises(PR.RegistryError, match="reported protein label"):
        PR.parse_registry(_doc("  - {row: A, table: FRANCE_IDENTITY_UNRESOLVED, category: identity_unresolved, "
                               "site: france, record: \"SYN-FRA-01\"}\n"))


def test_label_tables_take_no_record():
    entry = ("  - {row: A, table: USA_POSITION_TYPO, category: label_typo, site: usa, record: %s, source_value: \"a1b\", "
             "used_value: \"A1B\"}\n")
    assert PR.parse_registry(_doc(entry % "null", synthetic=False)).entries[0].record is None
    with pytest.raises(PR.RegistryError, match="record must be null"):
        PR.parse_registry(_doc(entry % '"SYN-USA-01"'))
    with pytest.raises(PR.RegistryError, match="field"):
        PR.parse_registry(_doc("  - {row: A, table: FRANCE_CDNA_TYPO, category: label_typo, site: france, "
                               "source_value: \"A1B\", used_value: \"A2B\"}\n"))


def test_missing_file_raises_clear_error(tmp_path, monkeypatch):
    monkeypatch.delenv(PR.SYNTHETIC_ENV, raising=False)
    monkeypatch.setenv(PR.REGISTRY_ENV, str(tmp_path / "absent.yaml"))
    with pytest.raises(PR.PrivateInputMissing, match="KCNH2_REGISTRY"):
        PR.load_registry()
    assert PR.load_registry(allow_missing=True).entries == ()


def test_real_mode_refuses_a_synthetic_registry(monkeypatch):
    monkeypatch.delenv(PR.SYNTHETIC_ENV, raising=False)
    with pytest.raises(PR.RegistryError, match="synthetic"):
        PR.load_registry(UNIT)
