"""Frozen ClinVar snapshot: matching of the reported variants (cDNA first, else protein) on NM_000238.

Actual ClinVar classifications are always retained; the analysis grouping is `rules/clinvar_group.py`. Matching uses
NM_000238, never an unqualified isoform alias. A reported cDNA may omit the "c." prefix.
"""
from __future__ import annotations

import gzip
import json
import re
import unicodedata
from functools import lru_cache

import numpy as np
import pandas as pd

from kcnh2_breakthrough.harmonise.text import _AMINO_ACID_MAP
from kcnh2_breakthrough.rules.clinvar_group import UNRESOLVED_ALLELE, UNRESOLVED_SOURCE, analysis_group
from kcnh2_breakthrough import inputs

SNAPSHOT = inputs.path("clinvar_snapshot", verify=False)


def normalize_protein(value):
    """Protein label in one-letter form without spaces or the 'p.' prefix (for example A561V)."""
    if pd.isna(value):
        return ""
    text = unicodedata.normalize("NFKD", str(value)).encode("ascii", "ignore").decode()
    text = re.sub(r"\s+", "", text).replace("p.", "").replace("P.", "")
    text = re.sub("isol", "I", text, flags=re.I)
    for triplet, single in _AMINO_ACID_MAP.items():
        text = re.sub(triplet, single, text, flags=re.I)
    return text.upper().strip("()")


def normalize_cdna(value, allow_bare=False):
    """cDNA substitution of a label (for example 1682C>T), or an empty string."""
    text = re.sub(r"\s+", "", unicodedata.normalize("NFKC", str(value)))
    matches = re.findall(r"c\.(\d+(?:[+-]\d+)?[ACGT]>[ACGT])", text, flags=re.I)
    if not matches and allow_bare and re.fullmatch(r"\d+(?:[+-]\d+)?[ACGT]>[ACGT]", text, flags=re.I):
        matches = [text]
    return "c." + matches[0].upper() if len(matches) == 1 else ""


def is_inframe_protein(value):
    """True for an in-frame deletion, duplication, insertion or deletion-insertion label."""
    aa = "[ACDEFGHIKLMNPQRSTVWY]"
    return bool(re.fullmatch(rf"{aa}\d+(?:_{aa}\d+)?(?:DELINS|DEL|DUP|INS){aa}*", normalize_protein(value)))


@lru_cache(maxsize=1)
def load_index():
    """The frozen ClinVar snapshot with its records indexed by protein and by cDNA label."""
    with gzip.open(SNAPSHOT, "rt", encoding="utf-8") as handle:
        snapshot = json.load(handle)
    by_protein, by_cdna = {}, {}
    for record in snapshot["records"].values():
        title = record["title"]
        if not re.match(r"^NM_000238\.\d+\(KCNH2\):", title):
            continue
        cdna = normalize_cdna(title)
        protein = re.search(r"\(p\.([^()]*)\)", title)
        if cdna:
            by_cdna.setdefault(cdna, []).append(record)
        if protein:
            by_protein.setdefault(normalize_protein(protein.group(1)), []).append(record)
    return snapshot, by_protein, by_cdna


def annotate(protein, cdna=""):
    """ClinVar classification of one variant from the frozen snapshot, matched by cDNA first and by protein otherwise.
    """
    snapshot, by_protein, by_cdna = load_index()
    key, nucleotide = normalize_protein(protein), normalize_cdna(cdna, allow_bare=True)
    candidates = by_cdna.get(nucleotide, []) if nucleotide else []
    basis = "exact NM_000238 cDNA" if candidates else "NM_000238 protein only"
    if not candidates:
        candidates = by_protein.get(key, [])
    # A malformed/unresolved source label is not evidence of absence from ClinVar.
    resolved = bool(re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]\d+[ACDEFGHIKLMNPQRSTVWY]", key)) or is_inframe_protein(protein)
    if not candidates:
        description = "Not found" if resolved else UNRESOLVED_SOURCE
        group, binary = analysis_group(description)
        return dict(clinvar_description=description, clinvar_analysis_group=group,
                    clinvar_binary=binary, clinvar_match_basis="no matched canonical record",
                    clinvar_accessions="", clinvar_review_status="", clinvar_conditions="",
                    clinvar_candidate_count=0, clinvar_snapshot_utc=snapshot["retrieved_utc"])
    descriptions = sorted({r["germline_classification"].get("description", "") for r in candidates})
    groups = {analysis_group(x)[0] for x in descriptions}
    description = "; ".join(descriptions)
    if len(groups) == 1 and "Unresolved/conflicting" not in groups:
        group = next(iter(groups))
        binary = 1.0 if group == "P/LP" else 0.0
    else:
        group, binary = "Unresolved/conflicting", np.nan
    if len(groups) > 1:
        # Different nucleotide alleles with the same protein change are not interchangeable.
        # Retain unresolved identity when candidate alleles disagree on the binary group.
        group, binary = UNRESOLVED_ALLELE, np.nan
    candidate_descriptions = description
    if basis == "exact NM_000238 cDNA" and key:
        protein_keys = {normalize_protein(m[1]) for r in candidates
                        if (m := re.search(r"\(p\.([^()]*)\)", r["title"]))}
        if key not in protein_keys:
            description = "Unresolved source identity (cDNA/protein disagreement)"
            group, binary = UNRESOLVED_SOURCE, np.nan
            basis = "cDNA/protein disagreement; candidate record not assigned"
    return dict(clinvar_description=description, clinvar_analysis_group=group, clinvar_binary=binary,
                clinvar_candidate_descriptions=candidate_descriptions,
                clinvar_match_basis=basis if len(candidates) == 1 else basis + "; multiple nucleotide alleles",
                clinvar_accessions="; ".join(sorted({r["accession_version"] for r in candidates})),
                clinvar_review_status="; ".join(sorted({r["germline_classification"].get("review_status", "") for r in candidates})),
                clinvar_conditions="; ".join(sorted({t["trait_name"] for r in candidates for t in r["germline_classification"].get("trait_set", [])})),
                clinvar_candidate_count=len(candidates), clinvar_snapshot_utc=snapshot["retrieved_utc"])


def annotate_frame(frame):
    """Add the ClinVar classification and analysis group to every row of a frame."""
    out = frame.copy()
    rows = []
    cache = {}
    for _, row in out.iterrows():
        cdna = next((row[c] for c in ["nucleotide_rev", "nucleotide_orig"]
                     if c in row and pd.notna(row[c]) and normalize_cdna(row[c], allow_bare=True)), "")
        key = (normalize_protein(row.variant_id), normalize_cdna(cdna, allow_bare=True))
        if key not in cache:
            cache[key] = annotate(row.variant_id, cdna)
        rows.append(cache[key])
    annotations = pd.DataFrame(rows, index=out.index)
    for column in annotations:
        out[column] = annotations[column]
    for old in ["clinvar", "clinvar.description"]:
        if old in out:
            out[old + "_legacy"] = out[old]
    out["clinvar"] = out.clinvar_binary
    out["clinvar.description"] = out.clinvar_description
    return out
