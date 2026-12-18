"""French site response to the variant-identity queries.

Rule in force: a reported label is corrected only when the reported cDNA or a site response supports the correction.
The French site answered queries about registry records whose protein change and cDNA disagreed. Every answered record
is an entry of the private registry (table FRANCE_IDENTITY_ANSWER: the record, the label and cDNA as first reported,
the answer, whether the answer resolves the identity, and whether the record is also in the longitudinal return). The
answer is read from the pinned workbook, ignoring struck-through text, and must match the registry exactly: the same
records, each with its registered answer. An answer that gives a protein change consistent with its cDNA resolves the
identity: the record takes the answered label, with its assay, ClinVar and AlphaMissense values. An answer that still
disagrees leaves the record unresolved; its variant label is cleared and it stays out of scope
(`additional_variants`). Answered records that also appear in the longitudinal return are corrected there too. Runs
report the answers only as counts by category.

Spec: ANALYSIS_RULES.md, Additional variants and unresolved variant identity.
"""
from __future__ import annotations

import hashlib
from dataclasses import dataclass

import numpy as np
from openpyxl import load_workbook
from openpyxl.cell.rich_text import CellRichText, TextBlock

from ..ingest.clinvar import normalize_cdna, normalize_protein
from .. import inputs
from .exposure import per_model_unit
from .record_corrections import tables

SOURCE = inputs.path("bichat_variant_questions", verify=False)


@dataclass(frozen=True)
class Response:
    """One answer of the French site to a variant-identity query, with its registry entry."""
    protein: str
    cdna: str
    original_protein: str
    original_cdna: str
    resolved: bool                  # the answer gives a protein change consistent with its cDNA
    in_longitudinal_return: bool    # the record is also in the longitudinal return (else registry only)


def registered_answers():
    """Registry entries of the answered records: record (lower case, as the workbook IDs are read) -> (answer protein,
    answer cDNA, first-reported protein, first-reported cDNA, resolved, in the longitudinal return)."""
    return {str(k).strip().lower(): v for k, v in tables().FRANCE_IDENTITY_ANSWER.items()}


def _retained_text(value):
    if not isinstance(value, CellRichText):
        return value
    return "".join(str(run) for run in value if not isinstance(run, TextBlock) or not run.font.strike)


def read_responses(source=SOURCE):
    """Read only ID and variant columns from the pinned, rich-text-marked response and check every answer against its
    registry entry (same records, same answers)."""
    if hashlib.sha256(source.read_bytes()).hexdigest() != inputs.require_pin("bichat_variant_questions"):
        raise ValueError("Bichat response differs from the reviewed workbook")
    registered = registered_answers()
    book = load_workbook(source, rich_text=True, read_only=True)
    try:
        sheet = book["KCNH2 Variant Carrier List"]
        responses = {}
        for patient_id, cdna, protein in sheet.iter_rows(min_row=3, min_col=3, max_col=5, values_only=True):
            if patient_id is None and cdna is None and protein is None:
                continue
            key = str(patient_id).strip().lower()
            allele = normalize_protein(_retained_text(protein)), normalize_cdna(_retained_text(cdna))
            entry = registered.get(key)
            if not patient_id or key in responses or entry is None or allele != tuple(entry[:2]):
                raise ValueError("Unexpected or duplicate entry in the Bichat response")
            responses[key] = Response(*allele, *entry[2:])
        if set(responses) != set(registered):
            raise ValueError("Incomplete Bichat variant responses")
        return responses
    finally:
        book.close()


def _matched(frame, *, registry):
    """Match by site and local ID, verify both original source fields before use."""
    responses = read_responses()
    france = frame[frame.cohort.eq("france")]
    subset = france[france.patient_id.isin(responses)]
    if registry:
        expected = set(responses)
    else:
        # Only the answered records registered as part of the longitudinal return are expected there.
        expected = {key for key, r in responses.items() if r.in_longitudinal_return}
    if subset.patient_id.duplicated().any() or set(subset.patient_id) != expected:
        raise ValueError("Bichat response keys do not match the expected source population")
    for i, row in subset.iterrows():
        response = responses[row.patient_id]
        protein = row.source_protein if registry else row.protein_orig
        cdna = row.source_nucleotide if registry else row.nucleotide_orig
        if (normalize_protein(protein), normalize_cdna(cdna)) != (response.original_protein, response.original_cdna):
            raise ValueError("Bichat source variant differs from the reviewed original")
        if normalize_protein(row.variant_id) != response.original_protein:
            raise ValueError("Unexpected prior variant key for Bichat response")
        yield i, response


def _record_response(frame, index, response):
    frame.loc[index, "bichat_reported_protein"] = response.protein
    frame.loc[index, "bichat_reported_cdna"] = response.cdna
    frame.loc[index, "bichat_identity_status"] = "confirmed" if response.resolved else "unresolved"
    frame.loc[index, "variant_id"] = response.protein if response.resolved else np.nan


def correct_inventory(frame, is_missense):
    """Apply the French site answers to the registry inventory and recompute the missense flag of each answered record
    (ANALYSIS_RULES.md, Additional variants and unresolved variant identity).
    """
    out = frame.copy()
    for i, response in _matched(frame, registry=True):
        _record_response(out, i, response)
        out.loc[i, "is_missense"] = response.resolved and is_missense(response.protein)
    return out


def correct_longitudinal(frame, features, peak_table):
    """Apply the French site answers to the longitudinal rows: every allele-keyed field (labels, assay, ClinVar,
    AlphaMissense, gnomAD) follows the answered label; the original source calls and the clinical data are kept.
    """
    out = frame.copy()
    for i, response in _matched(frame, registry=False):
        _record_response(out, i, response)
        allele = out.at[i, "variant_id"]
        out.loc[i, ["variant_id_clean", "var_clean", "var"]] = allele
        out.loc[i, ["protein_rev", "nucleotide_rev"]] = [response.protein, response.cdna]
        for field in ["gnomad.v4", "clinvar", "clinvar.description", "score_SE", "am_pathogenicity"]:
            out.at[i, field] = features.at[allele, field] if response.resolved else np.nan
        for field in ["peak_tail", "traff_score", "LQT2_penetrance_adj"]:
            raw = np.nan
            if response.resolved:
                raw = peak_table.at[allele] if field == "peak_tail" else features.at[allele, field]
            out.at[i, field + "_raw"] = raw
            out.at[i, field] = per_model_unit(field, raw)
    return out
