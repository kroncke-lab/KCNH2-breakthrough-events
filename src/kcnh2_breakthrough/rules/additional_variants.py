"""Additional variants and unresolved variant identity.

Rule in force: a carrier is excluded when an additional variant is documented as explanatory: a clearly pathogenic
variant in another long QT syndrome gene (registry, all sites), or an additional KCNH2 variant classified pathogenic
or likely pathogenic in ClinVar (French registry records naming several substitutions). Variants of uncertain
significance in other genes do not exclude a carrier, and a blank second-variant field is not read as a negative
test. USA records whose reported KCNH2 protein change matches the KCNQ1 reference residue and not the KCNH2 residue
are excluded, because the gene cannot be confirmed (registry table of USA exclusions). A record whose reported protein
change and cDNA describe different substitutions is excluded until the site resolves it; no allele is inferred.
Before the French site answered, the unresolved records were listed in the private registry (table
FRANCE_IDENTITY_UNRESOLVED: the record and its reported label); once its answers are applied (`site_response`), a
record is unresolved when the answer still disagrees.

Spec: ANALYSIS_RULES.md, Additional variants and unresolved variant identity.
"""
from __future__ import annotations

import pandas as pd

from kcnh2_breakthrough.ingest.clinvar import annotate
from kcnh2_breakthrough.rules.record_corrections import tables

UNRESOLVED_EXCLUSION = "variant identity unresolved (protein and DNA changes disagree)"
SECOND_VARIANT_EXCLUSION = "documented explanatory additional variant"
#: Reason under which the registry excludes a USA record whose label matches KCNQ1.
KCNQ1_LABEL = "variant label matches KCNQ1"


def second_label_pathogenic(labels) -> bool:
    """True when any substitution after the first in a record is classified P/LP in ClinVar."""
    return any(annotate(v)["clinvar_binary"] == 1 for v in labels[1:])


def unresolved_before_answer(cohort, record, variant_id) -> bool:
    """True for a French record that the registry lists as unresolved before the site answered, while it still carries
    the reported label."""
    if str(cohort).strip().lower() != "france":
        return False
    entry = {str(k).strip().lower(): v for k, v in tables().FRANCE_IDENTITY_UNRESOLVED.items()}.get(str(record).strip().lower())
    return entry is not None and str(variant_id).strip().upper() == entry[0].strip().upper()


def unresolved_identity(inventory: pd.DataFrame, site_response_applied: bool) -> pd.Series:
    """Rows whose variant identity is unresolved: by the site's answer when applied, else by the registry list."""
    if site_response_applied:
        return inventory.bichat_identity_status.eq("unresolved")
    return pd.Series([unresolved_before_answer(c, r, v) for c, r, v in
                      zip(inventory.cohort, inventory.patient_id, inventory.variant_id)], index=inventory.index)
