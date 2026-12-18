"""Assigning variant measurements to patients: label normalisation and documented relabels.

Rule in force: protein changes are written in one-letter notation and matched exactly to the variant-level table. A
reported label is corrected only when the reported cDNA, a documented typing slip or a site response supports the
correction (site responses: `rules/site_response.py`). The corrections in force:
- USA labels with impossible KCNH2 positions are read at the position the variant table holds (no cDNA is recorded
  at the USA site; `harmonise/text.py` applies them while parsing; private registry table USA_POSITION_TYPO);
- French protein typos are read from their reported cDNA (`france_cdna_corrections`; table FRANCE_CDNA_TYPO);
- spellings of one variant, including typing slips in an amino-acid name, are read as that variant (table
  LABEL_ALIAS), and an assay value stored in the variant table under the wrong key moves to the right key (table
  ASSAY_KEY_FIX);
- USA and Italian labels are joined to the variant-table key they are stored under (tables USA_FEATURE_KEY and
  ITALY_FEATURE_KEY);
- a Japanese record with a blank protein field takes its protein change from the free-text variant field, accepted
  only when the reference residue matches KCNH2 (the first matching missense change when several are written).
The site-specific label maps are held in the private registry because each was read from a site file; runs report
them only as counts by category.

Spec: ANALYSIS_RULES.md, Assigning variant measurements to patients; Additional variants and unresolved variant identity.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np
import pandas as pd

def _registry():
    """Registry tables of the active (private or synthetic) registry; imported here to avoid an import cycle."""
    from kcnh2_breakthrough.rules.record_corrections import tables
    return tables()


def usa_position_corrections() -> Dict[str, str]:
    """USA labels at impossible KCNH2 positions: compact lower-case label -> label at the variant-table position."""
    return _registry().USA_POSITION_TYPO


def usa_feature_keys() -> Dict[str, Tuple[str, str]]:
    """USA labels joined to the variant-table key they are stored under: label -> (key, reason)."""
    return _registry().USA_FEATURE_KEY


def italy_feature_keys() -> Dict[str, Tuple[str, str]]:
    """Italian labels joined to the variant-table key they are stored under: label -> (key, reason)."""
    return _registry().ITALY_FEATURE_KEY


def label_aliases() -> Dict[str, str]:
    """Spellings of one variant (upper case, no spaces) -> canonical label."""
    return _registry().LABEL_ALIAS


def assay_key_corrections() -> Dict[str, str]:
    """Assay values stored under the wrong key in the variant table: wrong key -> right key."""
    return _registry().ASSAY_KEY_FIX


def france_cdna_typos() -> Dict[Tuple[str, str], str]:
    """French protein typos and the cDNA that settles them: (reported label, cDNA upper case, no spaces) -> label."""
    return _registry().FRANCE_CDNA_TYPO


def canonical_label(value):
    """Map a documented alias to its canonical label; leave every other label unchanged."""
    if pd.isna(value):
        return value
    return label_aliases().get(str(value).upper().strip(), value)


def peak_tail_table(features: pd.DataFrame) -> pd.Series:
    """Peak tail current loss (0-4 score) by upper-case variant key, first row per key, with the assay-key
    corrections applied."""
    f = features.copy()
    f["key"] = f["var"].astype(str).str.upper().str.strip()
    f = f.drop_duplicates("key", keep="first").set_index("key")
    table = f["peak_tail"].astype(float).copy()
    for wrong, right in assay_key_corrections().items():
        if wrong in table.index and pd.notna(table[wrong]):
            table[right] = table[wrong]
            table[wrong] = np.nan
    return table


def france_cdna_corrections(harmonised: pd.DataFrame) -> pd.DataFrame:
    """French rows whose protein label is a typo settled by the reported cDNA, relabelled (variant and protein)."""
    corrected = harmonised.copy()
    variant = corrected["variant_id"].astype("string").str.strip()
    nucleotide = corrected["nucleotide_orig"].astype("string").str.replace(r"\s+", "", regex=True).str.upper()
    for (label, cdna), right in france_cdna_typos().items():
        mask = variant.str.upper().eq(label) & nucleotide.eq(cdna)
        corrected.loc[mask, "variant_id"] = right
        corrected.loc[mask, "protein_rev"] = right
    return corrected


def france_registry_label(protein: str, cdna) -> str:
    """Protein label of a French registry record, with the cDNA-settled corrections applied (the registry workbook is
    matched on the cDNA alone)."""
    dna = re.sub(r"\s+", "", str(cdna)).lower()
    by_cdna = {re.sub(r"\s+", "", c).lower(): right for (_, c), right in france_cdna_typos().items()}
    return by_cdna.get(dna, protein)


def kcnh2_reference(alpha_missense_path: Path) -> Dict[int, str]:
    """Reference residue per position of KCNH2 (UniProt Q12809), read from the AlphaMissense table."""
    am = pd.read_csv(alpha_missense_path, sep="\t", usecols=["protein_variant"])
    pv = am["protein_variant"].str.extract(r"^([A-Z])(\d+)[A-Z]$")
    pv = pv.dropna().drop_duplicates()
    return {int(p): a for a, p in zip(pv[0], pv[1])}


def japan_protein_from_text(text: object, ref: Dict[int, str]) -> Tuple[Optional[str], str]:
    """Protein change from the Japanese free-text variant field; returns (label or None, note).

    cDNA in parentheses is ignored. An in-frame deletion is accepted when its residue matches KCNH2. Otherwise
    substitutions whose reference residue matches KCNH2 and that change the residue are candidates; the first is
    taken (the note says when several were written). A first token that is not a protein label gives None.
    """
    if not isinstance(text, str) or not text.strip():
        return None, "blank"
    t = re.sub(r"[（(][^)）]*[)）]", " ", text)
    m = re.search(r"\bdel([A-Z])(\d{1,4})\b", t)
    if m:
        pos = int(m.group(2))
        if ref.get(pos) == m.group(1):
            return f"{m.group(1)}{pos}del", "in-frame deletion"
    cands = []
    for a, p, b in re.findall(r"\b([A-Z])(\d{1,4})([ACDEFGHIKLMNPQRSTVWY])\b", t):
        p = int(p)
        if a == b or ref.get(p) != a:
            continue  # synonymous, or reference residue does not match KCNH2
        cands.append(f"{a}{p}{b}")
    if cands:
        return cands[0], ("missense" if len(cands) == 1 else f"multiple missense {cands}; first taken")
    tok = t.strip().split()[0].rstrip(",") if t.strip() else None
    if tok and not (re.match(r"^[A-Z]\d{1,4}", tok) or tok.upper().startswith("IVS")):
        return None, f"no protein-level label in {text!r}"
    if tok and re.fullmatch(r"[A-Z]\d{1,4}[ACDEFGHIKLMNPQRSTVWY]", tok):
        return None, f"no usable protein label ({tok!r} synonymous or reference mismatch)"
    return tok, "non-missense / unmeasured"
