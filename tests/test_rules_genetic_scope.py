"""rules/genetic_scope.py, rules/additional_variants.py, rules/variant_labels.py (invented labels and inventories)."""
import numpy as np
import pandas as pd
import pytest

from kcnh2_breakthrough.rules import additional_variants, genetic_scope as G, variant_labels as V
from kcnh2_breakthrough.rules.record_corrections import tables
from rule_helpers import kcnh2_reference


@pytest.fixture(autouse=True)
def public_reference(monkeypatch):
    """Use the public UniProt Q12809 sequence as the KCNH2 reference."""
    ref = kcnh2_reference()
    monkeypatch.setattr(G, "reference", lambda: ref)
    return ref


@pytest.mark.parametrize("label,missense", [("A561V", True), ("p.Ala561Val", True), ("A561A", False),
                                            ("G561V", False), ("A561fs", False), ("M1V", True)])
def test_missense_needs_a_changed_residue_matching_kcnh2(label, missense):
    assert G.is_missense(label) is missense


@pytest.mark.parametrize("label,start_loss", [("M1V", True), ("p.Met1Thr", True), ("M2V", False), ("M1M", False)])
def test_start_loss(label, start_loss):
    assert G.is_start_loss(label) is start_loss


def test_in_frame_and_free_text_labels(public_reference):
    aa = public_reference[102]
    assert G.is_inframe(f"{aa}102DUP") and not G.is_inframe(f"{aa}102V")
    assert G.protein_labels("p.Ala561Val, p.Leu212Pro") == ["A561V", "L212P"]
    assert G.protein_labels("c.123delA (p.Leu41fs)") == []


def _inventory(rows):
    return pd.DataFrame(rows, columns=["cohort", "patient_id", "variant_id", "is_missense", "explanatory_second_variant"])


def _unresolved_entry():
    """A record the (synthetic) registry lists as unresolved before the site answered, and its reported label."""
    record, (label, _) = next(iter(tables().FRANCE_IDENTITY_UNRESOLVED.items()))
    return record, label


def test_scope_flags_and_first_exclusion(public_reference):
    dup = f"{public_reference[102]}102DUP"
    record, label = _unresolved_entry()
    inv = _inventory([
        ("usa", "SYN-1", "A561V", True, False),          # in scope
        ("usa", "SYN-2", "M1V", True, False),            # start-loss
        ("italy", "SYN-3", dup, False, False),           # in-frame, measured: out
        ("france", record, label, True, False),          # unresolved identity (registry list)
        ("japan", "SYN-5", "A561V", True, True),         # explanatory additional variant
        ("france", "SYN-6", "L212PRP", False, False),    # relabelled to L212P (synthetic registry), then missense
    ])
    out = G.apply_scope(inv, measured={dup, "A561V"}, site_response_applied=False)
    assert out.in_scope.tolist() == [True, False, False, False, False, True]
    assert out.scope_exclusion.tolist() == [
        "", G.START_LOSS_EXCLUSION, G.NOT_MISSENSE_EXCLUSION, additional_variants.UNRESOLVED_EXCLUSION,
        additional_variants.SECOND_VARIANT_EXCLUSION, ""]
    assert out.variant_id.iloc[5] == "L212P" and bool(out.is_missense.iloc[5])
    assert out.peak_tail_measured.tolist() == [True, False, True, False, True, False]
    assert list(out.columns[-7:]) == ["initiator_substitution", "variant_scope_ok", "is_inframe", "peak_tail_measured",
                                      "identity_unresolved", "in_scope", "scope_exclusion"]


def test_unresolved_identity_after_the_site_answered():
    record, label = _unresolved_entry()
    inv = _inventory([("france", "SYN-1", np.nan, False, False), ("france", record, label, True, False),
                      ("france", record, "A561V", True, False), ("italy", record, label, True, False)])
    inv["bichat_identity_status"] = ["unresolved", "confirmed", "confirmed", "confirmed"]
    assert additional_variants.unresolved_identity(inv, True).tolist() == [True, False, False, False]
    # before the answer: the registered record, only while it carries the reported label, and only at its site
    assert additional_variants.unresolved_identity(inv, False).tolist() == [False, True, False, False]


def test_documented_relabels():
    # invented spellings and assay key of the synthetic registry (tables LABEL_ALIAS and ASSAY_KEY_FIX)
    assert V.canonical_label("K757,Ins") == "K757_L760DUP" and V.canonical_label("l212prp") == "L212P"
    assert V.canonical_label("A561V") == "A561V" and pd.isna(V.canonical_label(np.nan))
    table = V.peak_tail_table(pd.DataFrame({"var": ["K757L", "A561V", "a561v"], "peak_tail": [3.75, 2.0, 1.0]}))
    assert np.isnan(table["K757L"]) and table["K757_L760DUP"] == 3.75 and table["A561V"] == 2.0


def test_french_typos_settled_by_cdna():
    # invented typos of the synthetic registry (table FRANCE_CDNA_TYPO)
    assert V.france_cdna_typos() == {("V481A", "C.1253T>C"): "V418A", ("L265P", "C.767T>C"): "L256P"}
    rows = pd.DataFrame({"variant_id": ["V481A", "V481A", "L265P"], "protein_rev": ["", "", ""],
                         "nucleotide_orig": ["c.1253T>C", "c.1253T>G", "c. 767T>C"]})
    assert V.france_cdna_corrections(rows).variant_id.tolist() == ["V418A", "V481A", "L256P"]
    assert V.france_registry_label("X1Y", "c.767 T>C") == "L256P" and V.france_registry_label("A561V", "") == "A561V"


@pytest.mark.parametrize("text,expected", [
    # invented strings in the shapes of the Japanese free-text field (reference residues of KCNH2)
    ("L212P (C635T)", "L212P"), ("(C1252T) V418A", "V418A"), ("N470S （A1409G)", "N470S"),
    ("delK757 (del 2269-2271)", "K757del"), ("I458I (C1374T), F557F (C1671T), H587Q (C1761G)", "H587Q"),
])
def test_japan_protein_from_text(text, expected, public_reference):
    assert V.japan_protein_from_text(text, public_reference)[0] == expected


def test_japan_protein_text_rejects_reference_mismatch(public_reference):
    v, _ = V.japan_protein_from_text("C987T G31G (C93G)", public_reference)
    assert v != "C987T"
    assert V.japan_protein_from_text("", public_reference) == (None, "blank")
