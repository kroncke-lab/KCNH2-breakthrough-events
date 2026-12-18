"""ClinVar classification: analysis groups.

Rule in force: pathogenic and likely pathogenic are coded 1; benign, likely benign, uncertain significance,
conflicting, not provided and no matching record are coded 0. A record that cannot be assigned to one allele (the
reported cDNA names a different protein, or candidate alleles of the same protein change disagree) is left
unresolved (missing). The coding serves the analysis only and does not reclassify any variant. Matching to the
frozen snapshot is in `ingest/clinvar.py`.

Spec: ANALYSIS_RULES.md, ClinVar classification.
"""
from __future__ import annotations

import numpy as np

PATHOGENIC = {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}
REFERENCE = {"benign", "likely benign", "benign/likely benign", "uncertain significance", "not found"}
NOT_PROVIDED = {"not provided", "", "no classification provided"}
UNRESOLVED_SOURCE = "Unresolved source identity"
UNRESOLVED_ALLELE = "Unresolved allele identity"


def analysis_group(description):
    """(group, code) of a ClinVar classification: ("P/LP", 1.0), ("Reference (0)", 0.0) or
    ("Unresolved/conflicting", NaN) for a description outside both lists.
    """
    value = str(description).lower().strip()
    if value in PATHOGENIC:
        return "P/LP", 1.0
    if value in REFERENCE or "conflicting" in value or value in NOT_PROVIDED:
        return "Reference (0)", 0.0
    return "Unresolved/conflicting", np.nan
